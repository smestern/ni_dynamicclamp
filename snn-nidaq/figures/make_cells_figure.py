"""Figure 5: four patched neurons, recorded 2026-12-17 (fully spiking network).

    python figures/make_cells_figure.py [--png out.png]

Same style and rules as ``make_pitch_figures.py``: everything is computed from
``runs/`` (not in git) and nothing touches the DAQ. Prints every number shown.
"""
import argparse
import itertools
import json
import math

from make_pitch_figures import *  # noqa: F401,F403  (style, helpers, paths)
from make_pitch_figures import GRID, HERE, INK, MODEL, MUTED, NEURON, PALE, W

import compare_on_cell as cc

CONTROL, RECOVERY = "#a3a3a3", "#f9b592"
LAST_N = 300
# (cell, digits, run). Cell A was lost before its final test, so panel a uses the last
# LAST_N training images, each answered before the network learned from it.
RUNS = [("A", 3, "20261217_173901"), ("B", 3, "20261217_190637"), ("D", 3, "20261217_222037"),
        ("B", 5, "20261217_195038"), ("C", 5, "20261217_204358"), ("D", 5, "20261217_221030")]
STEADY = {"B": "20261217_191918", "C": "20261217_205526"}
TIMED = {"B": "20261217_195038", "C": "20261217_204358", "D": "20261217_221030"}
PULSES = {"B": "runs/20261217_193804_rhythm_BC.npz", "C": "runs/20261217_204336_rearm_traces.npz",
          "D": "runs/20261217_221007_rearm_traces.npz"}


def load(ts):
    d = dict(np.load(os.path.join(ROOT, "runs", f"{ts}_compare_traces.npz")))
    d["config"] = json.loads(str(d["config"]))
    return d


def ci(v):
    v = np.asarray(v, float)
    return (100 * v.mean(), *(100 * boot_ci(v)))


def new_images(d):
    """Right/wrong of both networks on the last LAST_N shared training images."""
    out = []
    for a in (0, 1):
        q = np.flatnonzero((d["phase"] == 0) & (d["arm"] == a))
        e = d["epoch"][q]
        nth = np.arange(len(q)) - np.searchsorted(e, e)         # position in the batch
        out.append({k: (d["pred"][i] == d["label"][i], d["baseline_mV"][i])
                    for k, i in zip(zip(e, nth), q)})
    keys = [k for k in sorted(set(out[0]) & set(out[1])) if max(o[k][1] for o in out) < -55]
    return [np.array([o[k][0] for k in keys[-LAST_N:]], float) for o in out]


def final(d, arm=0):
    m = np.flatnonzero((d["phase"] == 2) & (d["arm"] == arm))
    return m[np.argsort(d["item"][m])]


# --- the same currents into two model neurons -------------------------------

def lif_with_recovery(tau, rheo, half, width, rmax, ky=2.0, EL=-0.07, R=2e-4):
    """LIF that, after a spike, must first recover; recovery slows with current.
    Its voltage (``EL`` volts, ``R`` volts per pA) is held at threshold meanwhile."""
    st = dict(v=0.0, y=0.0, ready=True, rec=0.0, up=0)

    def sim(I, dt, spk_out=None):
        ms, (v, y, ready, rec, up), out = dt * 1e3, st.values(), []
        for i in I:
            v += ms / tau * (i - v)
            y += ms / ky * (i - y)
            z = EL + R * min(v, rheo)
            if up > 0:
                up, z = up - 1, 0.02
            elif ready:
                if v >= rheo:
                    ready, rec, up, z = False, 0.0, 8, 0.02
            else:
                rec += rmax / (1 + math.exp(min((y - half) / width, 50.0))) * dt
                ready = rec >= 1.0
            out.append(z)
        st.update(v=v, y=y, ready=ready, rec=rec, up=up)
        dummy._state["last_I"] = float(I[-1])
        return out
    return sim


def fit_recovery(name, cell, p):
    """Pick tau, rheobase and recovery speed on the pulse recording only."""
    z = np.load(os.path.join(ROOT, PULSES[name]))
    I = z["I_pA"] if "I_pA" in z else np.repeat(z["I_pA_per_ms"], 10, 1)
    th = cell["spike_detect_mV"] * 1e-3
    count = lambda v: detect_spikes(v, th, 20).reshape(20, 100).sum(1)
    pick, best = range(0, len(I), 3), None
    target = {i: count(z["V_mV"][i] * 1e-3) for i in pick}
    grid = itertools.product((5.0, cell["tau_ms"]), np.array([0.65, 0.78, 0.9]) * p["threshold_pA"],
                             (1.0, 1.5))
    for tau, rheo, k in grid:
        kw = dict(tau=tau, rheo=rheo, half=p["rearm_half_pA"], width=p["rearm_width_pA"],
                  rmax=k * p["rearm_max_Hz"], EL=cell["V_rest_mV"] * 1e-3,
                  R=cell["R_MOhm"] * 1e-6)
        f = lif_with_recovery(**kw)
        err = sum(np.abs(count(np.array(f([0.0] * 400 + I[i].tolist(), 1e-4))[400:])
                         - target[i]).sum() for i in pick)
        if best is None or err < best[0]:
            best = (err, kw)
    return best[1]


def swaps(name, d):
    """Right/wrong when the plain LIF, then the LIF with recovery, gets the
    neuron's final-test currents. Same decoder."""
    cfg = d["config"]
    cell = common.load_cell(os.path.join(ROOT, cfg["cell"]))
    with open(os.path.join(ROOT, cfg["rearm"])) as f:
        kw = fit_recovery(name, cell, json.load(f))
    clamp = cc.stand_in_clamp(argparse.Namespace(**cfg), cell)
    plain, out, m = dummy._simulate, [], final(d)
    try:
        net = cc.build_net(cfg, clamp)
        path = os.path.join(ROOT, "runs", f"{TIMED[name]}_compare_nets.pt")
        net.load_state_dict(torch.load(path, map_location="cpu")["neuron"])
        for f in (plain, lif_with_recovery(**kw)):
            dummy._simulate = f
            with torch.no_grad():
                o = net.head(net.features(clamp(torch.tensor(d["I_pA"][m]).T)))
            out.append((o.argmax(1).numpy() == d["label"][m]).astype(float))
    finally:
        dummy._simulate = plain
        clamp.close()
    print(f"cell {name}: recovery model", {k: round(float(v), 4) for k, v in kw.items()})
    return out


# --- drawing -----------------------------------------------------------------

SIZE = (W, 4.75)


def columns(ax, groups, colors, width=0.36):
    """``groups``: per group, a list of (mean, low, high)."""
    for g, vals in enumerate(groups):
        for j, (m, lo, hi) in enumerate(vals):
            x = g + (j - (len(vals) - 1) / 2) * (width + 0.03)
            ax.bar(x, m, width, color=colors[j], lw=0)
            ax.plot([x, x], [lo, hi], color=INK, lw=1)
            ax.annotate(f"{m:.0f}", (x, hi), (0, 2), textcoords="offset points",
                        ha="center", va="bottom", fontsize=7.5)
    percent_axis(ax)
    ax.set_xlim(-0.6, len(groups) - 0.4)


def key(ax, items, y=1.0, dx=0.0):
    x = dx
    for color, text, w in items:
        ax.annotate("■", (x, y), xycoords="axes fraction", color=color, fontsize=8, va="bottom")
        ax.annotate(text, (x, y), (9, 0.5), xycoords="axes fraction",
                    textcoords="offset points", color=INK, fontsize=7.5, va="bottom")
        x += w


def draw(fig, data, a, b, e):
    title = dict(loc="left", fontweight="bold", pad=19)
    ax = axes_in(fig, SIZE, 0.5, 2.95, 3.55, 1.25)
    letter(fig, SIZE, 0.05, SIZE[1] - 0.05, "a")
    ax.set_title("Learning through the neuron, in four neurons", **title)
    columns(ax, a, (NEURON, CONTROL))
    key(ax, [(NEURON, "learns through the neuron", 0.5), (CONTROL, "only the decoder learns", 0)], 1.02)
    for g, (_, n, _) in enumerate(RUNS):
        ax.plot([g - 0.45, g + 0.45], [100 / n] * 2, color=INK, lw=1, dashes=(3, 2))
    ax.axvline(2.5, color=PALE, lw=0.8)
    for x, text in ((1, "3 digits, steady current"), (4, "5 digits, timed current")):
        ax.annotate(text, (x, 0), (0, -24), xycoords=("data", "axes fraction"),
                    textcoords="offset points", ha="center", fontsize=7.5, color=MUTED)
    ax.annotate("chance", (5.45, 20), (2, 0), textcoords="offset points", fontsize=7,
                color=MUTED, va="center", annotation_clip=False)
    ax.set_xticks(range(len(RUNS)), [f"Neuron {c}" for c, _, _ in RUNS])
    ax.set_ylabel("Correct (%)")

    ax = axes_in(fig, SIZE, 5.0, 2.95, 2.1, 1.25)
    letter(fig, SIZE, 4.5, SIZE[1] - 0.05, "b")
    ax.set_title("Timing the current helps (5 digits)", **title)
    columns(ax, b, (PALE, NEURON))
    key(ax, [(PALE, "steady", 0.36), (NEURON, "timed", 0)], 1.02)
    ax.set_xticks(range(2), ["Neuron B\n(steady first)", "Neuron C\n(timed first)"])

    letter(fig, SIZE, 0.05, 2.3, "c")
    fig.text(0.5 / W, 2.27 / SIZE[1], "What neuron C learned: mean current and spikes per digit", fontsize=8.5,
             fontweight="bold", va="top")
    d, m = data["C"], final(data["C"])
    I, S, y = d["I_pA"][m], d["spikes"][m], d["label"][m]
    t = np.arange(I.shape[1]) * DT
    for k, g in enumerate(d["config"]["digits"]):
        x0, w = 0.5 + k * 0.7, 0.62
        top = axes_in(fig, SIZE, x0, 1.32, w, 0.55)
        top.axhline(0, color=GRID, lw=0.8)
        top.plot(t, I[y == k].mean(0), color=INK, lw=1.1)
        top.set(ylim=(-75, 185), xlim=(0, 120), xticks=[])
        top.set_title(f"{g}", fontsize=8.5, pad=2)
        low = axes_in(fig, SIZE, x0, 0.5, w, 0.75)
        r, c = np.nonzero(S[y == k])
        low.plot(c * DT, r, "|", color=NEURON, ms=1.6, mew=0.8)
        low.set(xlim=(0, 120), ylim=(50, -1), xticks=[0, 100], yticks=[])
        for s in ("left",):
            top.spines["bottom"].set_visible(False)
            low.spines[s].set_visible(False)
        if k:
            top.set_yticks([])
            top.spines["left"].set_visible(False)
        else:
            top.set_yticks([0, 150])
            top.set_ylabel("pA", labelpad=1)
            low.set_ylabel("50 trials", labelpad=10)
        if k == 2:
            low.set_xlabel("Time (ms)")

    ax = axes_in(fig, SIZE, 5.0, 0.5, 2.1, 1.25)
    letter(fig, SIZE, 4.5, 2.3, "d")
    ax.set_title("Same currents into a model", **title)
    columns(ax, e, (NEURON, MODEL, RECOVERY), 0.25)
    key(ax, [(NEURON, "neuron", 0.31), (MODEL, "standard", 0.34), (RECOVERY, "+ recovery", 0)], 1.02)
    ax.set_xticks(range(3), ["Neuron B", "Neuron C", "Neuron D"])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--png", default=None)
    png = p.parse_args().png
    torch.set_num_threads(2)
    a = []
    for c, n, ts in RUNS:
        ok = new_images(load(ts))
        a.append([ci(v) for v in ok])
        print(f"a: neuron {c}, {n} digits, {len(ok[0])} images: through the neuron %.1f [%.1f, %.1f]"
              % a[-1][0], "decoder %.1f [%.1f, %.1f]" % a[-1][1],
              "difference %.1f [%.1f, %.1f]" % ci(ok[0] - ok[1]))
    data, b, e = {c: load(TIMED[c]) for c in "BCD"}, [], []
    for c, d in data.items():
        m = final(d)
        new = (d["pred"] == d["label"])[m].astype(float)
        if c in STEADY:
            o = load(STEADY[c])
            mo = final(o)
            assert np.array_equal(d["image"][m], o["image"][mo])
            old = (o["pred"] == o["label"])[mo].astype(float)
            b.append([ci(old), ci(new)])
            print(f"b: neuron {c}: steady %.1f [%.1f, %.1f]" % b[-1][0],
                  "timed %.1f [%.1f, %.1f]" % b[-1][1],
                  "difference %.1f [%.1f, %.1f]" % ci(new - old))
        lif, rec = swaps(c, d)
        e.append([ci(new), ci(lif), ci(rec)])
        print(f"d: neuron {c}: standard %.1f [%.1f, %.1f]" % e[-1][1],
              "with recovery %.1f [%.1f, %.1f]" % e[-1][2],
              "neuron minus standard %.1f [%.1f, %.1f]" % ci(new - lif),
              "minus recovery %.1f [%.1f, %.1f]" % ci(new - rec))
    fig = plt.figure(figsize=SIZE, facecolor="white")
    draw(fig, data, a, b, e)
    out = os.path.join(HERE, "fig5_cells.svg")
    fig.savefig(out, metadata={"Title": "Four living neurons", "Date": None})
    if png:
        fig.savefig(png, dpi=170)
    print("wrote", os.path.relpath(out, ROOT))


if __name__ == "__main__":
    main()
