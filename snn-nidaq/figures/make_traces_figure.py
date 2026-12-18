"""Figure 6: recorded and model traces, and the gradients (neuron C, 2026-12-17).

    python figures/make_traces_figure.py [--png out.png]

Nothing touches the DAQ. Example trials are picked by a rule (``typical``: the
most common spike count, then the current closest to that group's mean). The
gradients are recomputed as in training: measured spikes forward, twin backward.
"""
import argparse
import json

import torch.nn.functional as F

from make_cells_figure import *  # noqa: F401,F403
from make_cells_figure import (CONTROL, MODEL, NEURON, PALE, RECOVERY, GRID, HERE, INK, MUTED,
                               PULSES, ROOT, TIMED, W, cc, final, fit_recovery, key,
                               lif_with_recovery, load)
from make_pitch_figures import TWIN
from cell_twin import CellTwin, RearmingTwin

PLAIN = "#8c8c8c"
SIZE = (W, 5.65)
SHOW = (0, 3, 7)                # digits in panel a
STEPS = (5, 10, 20, 40)         # pA, panel d


class Run:
    """Neuron C's final test, its network, its two twins and its two models."""

    def __init__(self):
        d = load(TIMED["C"])
        cfg = self.cfg = d["config"]
        cell = self.cell = common.load_cell(os.path.join(ROOT, cfg["cell"]))
        with open(os.path.join(ROOT, cfg["rearm"])) as f:
            rearm = json.load(f)
        m = final(d)
        self.I, self.V, self.S = d["I_pA"][m], d["V_mV"][m], d["spikes"][m].astype(np.float32)
        self.y, self.pred, self.image = d["label"][m].astype(int), d["pred"][m], d["image"][m]
        self.digits = list(cfg["digits"])
        self.clamp = cc.stand_in_clamp(argparse.Namespace(**dict(cfg, rearm=None)), cell)
        self.net = cc.build_net(cfg, self.clamp)
        path = os.path.join(ROOT, "runs", f"{TIMED['C']}_compare_nets.pt")
        self.net.load_state_dict(torch.load(path, map_location="cpu")["neuron"])
        plain = CellTwin.from_cell(DT, cell)
        self.twins = dict(plain=plain, recovery=RearmingTwin(DT, rearm=rearm, **plain.params))
        self.sims = dict(standard=dummy._simulate,
                         recovery=lif_with_recovery(**fit_recovery("C", cell, rearm)))
        self.lim = (-cfg["neg_abs_pA"], cfg["max_abs_pA"])

    def model(self, name, I):
        """``(V in mV, logits)`` of a model neuron given the currents ``I`` (n, T)."""
        old, dummy._simulate = dummy._simulate, self.sims[name]
        try:
            with torch.no_grad():
                out = self.clamp(torch.tensor(np.asarray(I, np.float32)).T)
                return out.V.numpy().T * 1e3, self.net.head(self.net.features(out))
        finally:
            dummy._simulate = old

    def wanted(self, name):
        """Minus the gradient of the loss with respect to the current, (n, ms)."""
        I = torch.tensor(self.I).T.requires_grad_(True)
        S = torch.tensor(self.S).T
        _, r = self.twins[name](I, torch.zeros(I.shape[1]))
        s = r + (S - r).detach()
        logits = self.net.head(s.reshape(self.net.T_enc, self.net.ratio, -1).sum(1).T)
        F.cross_entropy(logits, torch.tensor(self.y), reduction="sum").backward()
        return -I.grad.reshape(self.net.T_enc, self.net.ratio, -1).sum(1).T.numpy()

    def step_test(self):
        """Loss of the model neuron with recovery after moving every current by a
        step (RMS pA) along each gradient, or at random (mean of 5 draws)."""
        y, rng = torch.tensor(self.y), np.random.default_rng(0)

        def loss(X):
            logits = self.model("recovery", np.clip(X, *self.lim))[1]
            return float(F.cross_entropy(logits, y)), float((logits.argmax(1) == y).float().mean())

        def move(g, rms):
            g = g / np.sqrt((g ** 2).mean(1, keepdims=True)) * rms
            return loss(self.I + np.repeat(g, self.net.ratio, 1))

        out = {k: [loss(self.I)] + [move(self.wanted(k), s) for s in STEPS] for k in self.twins}
        rand = lambda: np.repeat(rng.normal(size=(len(y), self.net.T_enc // 5)), 5, 1)
        out["random"] = [out["plain"][0]] + [
            tuple(np.mean([move(rand(), s) for _ in range(5)], 0)) for s in STEPS]
        return out


def typical_trial(I, S):
    n = S.sum(1).astype(int)
    idx = np.flatnonzero(n == np.bincount(n).argmax())
    return idx[np.argmin(((I[idx] - I[idx].mean(0)) ** 2).mean(1))]


def smooth(g, k=5):
    return np.convolve(np.pad(g, k // 2, mode="edge"), np.ones(k) / k, mode="valid")


def arrows(ax, g, color, label=None):
    """A gradient, scaled to its own peak."""
    g = smooth(g)
    ax.plot(np.arange(len(g)) + 0.5, g / np.abs(g).max(), color=color, lw=1.4, label=label)


def bare(ax):
    ax.set(xticks=[], yticks=[])
    for s in ax.spines.values():
        s.set_visible(False)


def gradient_axis(ax, T):
    ax.axhline(0, color=INK, lw=0.8)
    ax.set(xlim=(0, T), ylim=(-1.15, 1.15), yticks=[-0.8, 0.8], xlabel="Time (ms)")
    ax.set_yticklabels(["less", "more"])
    ax.tick_params(axis="y", length=0)


def draw(fig, r):
    H = SIZE[1]
    head = dict(fontsize=8.5, fontweight="bold", va="top")

    # a: one current, three neurons
    letter(fig, SIZE, 0.05, H - 0.05, "a")
    fig.text(0.35 / W, (H - 0.07) / H, "The same current into the living neuron and two models", **head)
    t = np.arange(r.I.shape[1]) * DT
    rows = [("Current", INK), ("Living\nneuron", NEURON), ("Standard\nmodel", MODEL),
            ("Model with\nrecovery", RECOVERY)]
    tops, hs = (H - 1.12, H - 1.78, H - 2.44, H - 3.1), (0.5, 0.58, 0.58, 0.58)
    for c, g in enumerate(SHOW):
        k = r.digits.index(g)
        idx = np.flatnonzero((r.y == k) & (r.pred == k))
        i = idx[typical_trial(r.I[idx], r.S[idx])]
        Vs = [r.V[i]] + [r.model(n, r.I[i:i + 1])[0][0] for n in ("standard", "recovery")]
        x0, w = 1.0 + 2.0 * c, 1.75
        ax = axes_in(fig, SIZE, x0, H - 0.6, 0.3, 0.3)
        show_digit(ax, r.image[i])
        for j, (top, h, (name, col)) in enumerate(zip(tops, hs, rows)):
            ax = axes_in(fig, SIZE, x0, top, w, h)
            bare(ax)
            if j == 0:
                ax.axhline(0, color=GRID, lw=0.8)
                ax.plot(t, r.I[i], color=col, lw=1)
                ax.set_ylim(-80, 190)
            else:
                ax.plot(t, Vs[j - 1], color=col, lw=0.9)
                ax.set_ylim(-108, 45)
            ax.set_xlim(0, t[-1] + 4)
            if c == 0:
                fig.text(0.35 / W, (top + h / 2) / H, name, fontsize=8, va="center", color=INK)
            if c == 2 and j == 0:
                scalebar(ax, t[-1] + 3, 50, dy=100, yt="100\npA")
            if c == 2 and j == 1:
                scalebar(ax, t[-1] + 3, -45, dy=50, yt="50\nmV")
            if c == 2 and j == 3:
                scalebar(ax, 97, -98, dx=20, xt="20 ms")
        print(f"a: digit {g}, trial {i}: spikes living {int(r.S[i].sum())}, standard "
              f"{int((np.diff((Vs[1] > -15).astype(int)) > 0).sum())}, with recovery "
              f"{int((np.diff((Vs[2] > -15).astype(int)) > 0).sum())}")

    # b: steady current, ask for more spikes
    y0, h = 0.65, 0.75
    z = np.load(os.path.join(ROOT, PULSES["C"]))
    steady = np.flatnonzero((z["kind"] == 0) & (z["level_pA"] == z["level_pA"].max()))
    i = steady[typical_trial(z["I_pA_per_ms"][steady], z["spikes"][steady])]
    level = float(z["level_pA"][i])
    letter(fig, SIZE, 0.05, 2.4, "b")
    fig.text(0.35 / W, 2.38 / H, "Asking for more spikes", **head)
    ax = axes_in(fig, SIZE, 0.6, y0 + h + 0.12, 1.55, 0.5)
    ax.plot(np.arange(z["V_mV"].shape[1]) * DT, z["V_mV"][i], color=NEURON, lw=0.8)
    bare(ax)
    ax.set(xlim=(0, 200), ylim=(-95, 45))
    ax = axes_in(fig, SIZE, 0.6, y0, 1.55, h)
    for name, col in (("plain", PLAIN), ("recovery", TWIN)):
        x = torch.full((2000, 1), level, requires_grad=True)
        r.twins[name](x, torch.zeros(1))[1].sum().backward()
        g = x.grad.reshape(200, 10).sum(1).numpy()
        arrows(ax, g, col)
        print(f"b: steady {level:.0f} pA, {name} twin: mean d(spikes)/d(pA) {g.mean():+.2e} per ms")
    gradient_axis(ax, 200)
    ax.set_xticks([0, 100, 200])
    ax.set_ylabel("Wanted current", labelpad=1)
    for x, col, text in ((0.6, PLAIN, "plain twin"), (1.45, TWIN, "twin with recovery")):
        fig.text(x / W, 0.06 / H, "■", color=col, fontsize=8, va="center")
        fig.text((x + 0.12) / W, 0.06 / H, text, fontsize=7.5, va="center")

    # c: a mistake
    wrong = np.flatnonzero((r.y == r.digits.index(1)) & (r.pred == r.digits.index(3)))
    i = wrong[typical_trial(r.I[wrong], r.S[wrong])]
    letter(fig, SIZE, 2.45, 2.4, "c")
    fig.text(2.75 / W, 2.38 / H, "Fixing a 1 read as a 3", **head)
    ax = axes_in(fig, SIZE, 3.0, y0 + h + 0.12, 1.55, 0.5)
    ax.axhline(0, color=GRID, lw=0.8)
    ax.plot(t, r.I[i], color=INK, lw=1)
    for s in np.flatnonzero(r.S[i]) * DT:
        ax.plot([s, s], [195, 235], color=NEURON, lw=1.3)
    bare(ax)
    ax.set(xlim=(0, 120), ylim=(-80, 240))
    ax = axes_in(fig, SIZE, 3.0, y0, 1.55, h)
    for name, col in (("plain", PLAIN), ("recovery", TWIN)):
        arrows(ax, r.wanted(name)[i], col)
    gradient_axis(ax, 120)
    ax.set_xticks([0, 50, 100])
    print(f"c: trial {i} of {len(wrong)} such mistakes, spikes at",
          (np.flatnonzero(r.S[i]) * DT).round(1).tolist())

    # d: does following the gradient help?
    res = r.step_test()
    letter(fig, SIZE, 4.85, 2.4, "d")
    fig.text(5.15 / W, 2.38 / H, "Following each gradient", **head)
    ax = axes_in(fig, SIZE, 5.4, y0, 1.35, h + 0.62)
    for name, col, text in (("random", PALE, "random"), ("plain", PLAIN, "plain"),
                            ("recovery", TWIN, "recovery")):
        v = [x[0] for x in res[name]]
        ax.plot((0,) + STEPS, v, "-o", color=col, lw=1.4, ms=3)
        ax.annotate(text, (STEPS[-1], v[-1]), (5, 0), textcoords="offset points", va="center",
                    fontsize=7.5)
        print(f"d: {name:9s} loss", [round(float(x[0]), 3) for x in res[name]],
              "accuracy", [round(float(x[1]), 3) for x in res[name]])
    ax.set(ylim=(0, 1), yticks=[0, 0.5, 1], xlim=(-2, 42), xticks=[0, 20, 40],
           xlabel="Change in current (pA RMS)", ylabel="Loss")
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--png", default=None)
    png = p.parse_args().png
    torch.set_num_threads(2)
    r = Run()
    try:
        fig = plt.figure(figsize=SIZE, facecolor="white")
        draw(fig, r)
    finally:
        r.clamp.close()
    out = os.path.join(HERE, "fig6_traces.svg")
    fig.savefig(out, metadata={"Title": "Traces and gradients", "Date": None})
    if png:
        fig.savefig(png, dpi=170)
    print("wrote", os.path.relpath(out, ROOT))


if __name__ == "__main__":
    main()
