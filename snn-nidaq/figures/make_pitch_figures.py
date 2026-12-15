"""SVG figures of the 2026-12-11 rig recordings (cell 2, spikes-only readout).

    python figures/make_pitch_figures.py            # writes figures/*.svg

Everything is computed from the recordings in ``runs/`` (not in git). Nothing
touches the DAQ: the stand-in neuron is the LIF in ``ni_torch_dummy``, set
from the ~5 s calibration by ``common.lif_from_cell``.

Text stays text in the SVGs (Arial/Helvetica), so labels can be edited in
Inkscape or Illustrator.
"""
import logging
import os
import sys

import numpy as np
import torch

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, os.path.join(ROOT, os.pardir, "ni_interface")]

import common  # noqa: E402
import ni_torch_dummy as dummy  # noqa: E402
from ni_torch_layer import detect_spikes  # noqa: E402

# One colour per thing, the same in every figure.
NEURON = "#257de0"      # the living neuron
MODEL = "#f47230"       # the integrate-and-fire stand-in (swap test)
TWIN = "#00b894"        # the differentiable model used for gradients
INK, MUTED, GRID, PALE = "#191919", "#666666", "#e3e3e3", "#c4c4c4"

W = 7.2                 # figure width, inches (183 mm, a full journal page)
DT = 0.1                # DAQ step, ms
LAST = 20               # the swap test uses test trials from epochs > LAST

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
plt.rcParams.update({
    "svg.fonttype": "none", "svg.hashsalt": "snn-nidaq",
    "font.family": ["Arial", "Helvetica", "Liberation Sans", "sans-serif"],
    "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "text.color": INK, "axes.labelcolor": MUTED, "axes.edgecolor": PALE,
    "xtick.color": PALE, "ytick.color": PALE,
    "xtick.labelcolor": MUTED, "ytick.labelcolor": MUTED,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "lines.solid_capstyle": "round", "lines.solid_joinstyle": "round",
})


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------

def run_lif(I, cell):
    """The stand-in's V (mV) and spikes for the currents ``I`` (trials, T) pA."""
    dummy.reset_cell()
    dummy.set_cell(**common.lif_from_cell(cell))
    dummy.init_ni(dt_ms=DT)
    V, S = np.zeros(I.shape), np.zeros(I.shape, np.uint8)
    try:
        for i, x in enumerate(I):
            v, _ = dummy.run_step_loop(np.r_[np.zeros(500), x], DT)   # 50 ms settle
            V[i], S[i] = v[500:] * 1e3, detect_spikes(v, -0.005, 20)[500:]
    finally:
        dummy.clean_up()
        dummy.reset_cell()
    return V, S


def load_run(train_ts, before_ts, cell_ts):
    """One training run plus the swap test on its last epochs' test trials."""
    runs = os.path.join(ROOT, "runs", "20261211_")
    d = dict(np.load(f"{runs}{train_ts}_traces.npz"))
    before = np.load(f"{runs}{before_ts}_traces.npz")
    cell = common.load_cell(f"{runs}{cell_ts}_cell_reanalysed.json")
    digits = [int(x) for x in d["digits"]]

    sd = torch.load(f"{runs}{train_ts}_classifier.pt", map_location="cpu")["state_dict"]
    head = torch.nn.Sequential(torch.nn.Linear(10, 32), torch.nn.ReLU(),
                               torch.nn.Linear(32, len(digits)))
    head.load_state_dict({k[5:]: v for k, v in sd.items() if k.startswith("head.")})

    def answer(S):
        F = np.log1p(S.reshape(len(S), 10, -1).sum(-1).astype(np.float32))
        with torch.no_grad():
            return head(torch.tensor(F)).argmax(1).numpy()

    test = (d["split"] == 1)
    late = test & (d["epoch"] > LAST)
    r = {k: d[k][late] for k in ("I_pA", "V_mV", "spikes", "label", "epoch", "image")}
    r["V_lif"], r["S_lif"] = run_lif(r["I_pA"], cell)
    r["real"], r["lif"] = answer(r["spikes"]), answer(r["S_lif"])
    r["digits"] = digits

    # (images, epochs) tables, so that images are the unit of the statistics
    img = np.unique(r["image"], axis=0, return_inverse=True)[1].ravel()
    eps = np.unique(r["epoch"])
    at = np.array([[np.flatnonzero((img == k) & (r["epoch"] == e))[0] for e in eps]
                   for k in range(img.max() + 1)])
    pairs = np.triu_indices(len(eps), 1)
    R, P, y = r["real"][at], r["lif"][at], r["label"][at[:, 0]]
    r["y_img"] = y
    r["acc_real"] = (R == y[:, None]).mean(1)
    r["acc_lif"] = (P == y[:, None]).mean(1)
    r["self"] = np.array([(a[:, None] == a[None])[pairs].mean() for a in R])
    r["cross"] = (R == P).mean(1)

    n_ep = int(d["epoch"].max())
    r["test_acc"] = [np.mean(before["pred"] == before["label"])] + [
        np.mean((d["pred"] == d["label"])[test & (d["epoch"] == e)])
        for e in range(1, n_ep + 1)]
    cur = lambda I, lab: [I[lab == c, 200:].mean() for c in range(len(digits))]
    r["current"] = np.array([cur(before["I_pA"], before["label"])] + [
        cur(d["I_pA"][test & (d["epoch"] == e)], d["label"][test & (d["epoch"] == e)])
        for e in range(1, n_ep + 1)])
    return r


def boot_ci(v, n=10000):
    """95% bootstrap interval of the mean over images."""
    rng = np.random.default_rng(0)
    return np.percentile(v[rng.integers(0, len(v), (n, len(v)))].mean(1), [2.5, 97.5])


def typical(r, mask):
    """Index of the trial in ``mask`` with the modal spike count and the
    current closest to that group's mean current."""
    idx = np.flatnonzero(mask)
    n = r["spikes"][idx].sum(1).astype(int)
    idx = idx[n == np.bincount(n).argmax()]
    I = r["I_pA"][idx]
    return idx[np.argmin(((I - I.mean(0)) ** 2).mean(1))]


# ---------------------------------------------------------------------------
# Drawing helpers
# ---------------------------------------------------------------------------

def axes_in(fig, size, x, y, w, h, **kw):
    """Axes placed in inches from the bottom left of a (sub)figure."""
    return fig.add_axes([x / size[0], y / size[1], w / size[0], h / size[1]], **kw)


def letter(fig, size, x, y, s):
    if s:
        fig.text(x / size[0], y / size[1], s, fontsize=10, fontweight="bold",
                 ha="left", va="top")


def show_digit(ax, image):
    ax.imshow(image.reshape(28, 28), cmap="gray_r", interpolation="nearest")
    ax.set(xticks=[], yticks=[])
    for s in ax.spines.values():
        s.set(visible=True, color=PALE)


def scalebar(ax, x0, y0, dx=None, dy=None, xt="", yt=""):
    if dx:
        ax.plot([x0, x0 + dx], [y0, y0], color=INK, lw=1.2, solid_capstyle="butt")
        ax.annotate(xt, (x0 + dx / 2, y0), (0, -2), textcoords="offset points",
                    ha="center", va="top", fontsize=7, color=MUTED)
    if dy:
        ax.plot([x0, x0], [y0, y0 + dy], color=INK, lw=1.2, solid_capstyle="butt")
        ax.annotate(yt, (x0, y0 + dy / 2), (3, 0), textcoords="offset points",
                    ha="left", va="center", fontsize=7, color=MUTED)


t_ms = np.arange(1000) * DT


def draw_current(ax, I):
    """The current as injected (grey, updated every 1 ms) and its 4 ms mean.

    The encoder's units fire in lockstep every second step, so some digits
    reach the cell as a 500 Hz square wave on top of a steady level.
    """
    ax.step(t_ms[::10], I[::10], color=PALE, lw=0.6, where="post")
    half = 20
    mean = [I[max(0, i - half):i + half].mean() for i in range(len(I))]
    ax.plot(t_ms, mean, color=INK, lw=1.4)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

SCHEMATIC = (W, 2.75)


def schematic(fig, r, letters=("",)):
    size = SCHEMATIC
    letter(fig, size, 0.05, size[1] - 0.03, letters[0])
    bg = axes_in(fig, size, 0, 0, *size)
    bg.set(xlim=(0, size[0]), ylim=(0, size[1]))
    bg.axis("off")
    k = typical(r, (r["label"] == 1) & (r["real"] == 1))
    ym = 1.72                                              # height of the forward path

    def arrow(p, q, color=INK, rad=0.0, lw=1.3, ls="-"):
        bg.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=8,
                                     connectionstyle=f"arc3,rad={rad}", color=color,
                                     lw=lw, ls=ls, shrinkA=0, shrinkB=0))

    def label(x, s, sub=""):
        bg.text(x, 2.50, s, ha="center", va="center", fontsize=8.5, fontweight="bold")
        bg.text(x, 2.34, sub, ha="center", va="center", fontsize=7.5, color=MUTED)

    # image
    show_digit(axes_in(fig, size, 0.28, ym - 0.3, 0.6, 0.6), r["image"][k])
    label(0.58, "Image")
    arrow((0.95, ym), (1.17, ym))

    # spiking network
    cols = [(1.32, 5), (1.67, 6), (2.02, 1)]
    pos = [[(x, ym + (j - (n - 1) / 2) * 0.155) for j in range(n)] for x, n in cols]
    for a, b in zip(pos[:-1], pos[1:]):
        for p in a:
            for q in b:
                bg.plot(*zip(p, q), color=GRID, lw=0.6, zorder=1)
    for layer in pos:
        for p in layer:
            bg.add_patch(Circle(p, 0.05, fc="white", ec=INK, lw=1, zorder=2))
    label(1.67, "Spiking network", "64 neurons")
    arrow((2.12, ym), (2.34, ym))

    # current
    ax = axes_in(fig, size, 2.38, ym - 0.3, 0.78, 0.6)
    ax.step(t_ms[::10], r["I_pA"][k][::10], color=INK, lw=1.3, where="post")
    ax.axhline(0, color=PALE, lw=0.8, zorder=0)
    ax.set(xlim=(-2, 102), ylim=(-60, 300))
    ax.axis("off")
    bg.text(3.16, ym - 0.22, "0 pA", ha="right", va="top", fontsize=6.5, color=MUTED)
    label(2.77, "Current", "injected, 100 ms")
    arrow((3.2, ym), (3.42, ym))

    # the neuron (generic shape) and its pipette
    cx, cy = 3.98, ym - 0.02
    rng = np.random.default_rng(3)
    for a in np.deg2rad([105, 155, 205, 255, 305, 350]):
        p = np.array([cx, cy]) + 0.08 * np.array([np.cos(a), np.sin(a)])
        q = p + 0.16 * np.array([np.cos(a), np.sin(a)])
        bg.plot(*zip(p, q), color=NEURON, lw=2.4, zorder=2)
        for da in (-0.5, 0.45):
            b = a + da + rng.normal(0, 0.08)
            e = q + 0.13 * np.array([np.cos(b), np.sin(b)])
            bg.plot(*zip(q, e), color=NEURON, lw=1.3, zorder=2)
    bg.add_patch(Circle((cx, cy), 0.115, fc=NEURON, ec="none", zorder=3))
    tip, u = np.array([cx + 0.075, cy + 0.085]), np.array([0.72, 0.69])
    n = np.array([-u[1], u[0]])
    glass = [tip + 0.014 * n, tip + 0.45 * u + 0.075 * n,
             tip + 0.45 * u - 0.075 * n, tip - 0.014 * n]
    bg.add_patch(Polygon(glass, closed=True, fc="#f1f1f1", ec=MUTED, lw=0.9, zorder=4))
    bg.plot(*zip(tip + 0.10 * u, tip + 0.40 * u), color=MUTED, lw=0.9, zorder=5)
    label(3.98, "Living neuron", "patch clamp")
    arrow((4.4, ym), (4.62, ym))

    # its response
    ax = axes_in(fig, size, 4.66, ym - 0.3, 0.86, 0.6)
    ax.plot(t_ms, r["V_mV"][k], color=NEURON, lw=1.2)
    ax.set(xlim=(-2, 102), ylim=(-85, 45))
    ax.axis("off")
    label(5.09, "Spikes", "the only output used")
    arrow((5.56, ym), (5.78, ym))

    # decoder and answer
    bg.add_patch(FancyBboxPatch((5.84, ym - 0.17), 0.56, 0.34, fc="white", ec=INK, lw=1,
                                boxstyle="round,pad=0,rounding_size=0.06"))
    label(6.12, "Decoder", "small network")
    for yy in (-0.07, 0.0, 0.07):
        bg.plot([5.96, 6.28], [ym + yy] * 2, color=PALE, lw=1.6)
    arrow((6.44, ym), (6.66, ym))
    bg.text(6.86, ym, f"“{r['digits'][r['real'][k]]}”", ha="center", va="center",
            fontsize=16)
    label(6.86, "Answer")

    # backward path
    yb = 0.62
    bg.add_patch(FancyBboxPatch((3.2, yb - 0.2), 1.56, 0.4, fc="white", ec=TWIN, lw=1.6,
                                boxstyle="round,pad=0,rounding_size=0.08"))
    bg.text(3.98, yb, "Differentiable model\nof the neuron", ha="center", va="center",
            fontsize=8, linespacing=1.15)
    bg.plot([6.86, 6.86], [ym - 0.24, yb], color=TWIN, lw=1.5)
    arrow((6.86, yb), (4.8, yb), TWIN, lw=1.5)
    bg.plot([6.12, 6.12], [yb, ym - 0.45], color=TWIN, lw=1.5)
    arrow((6.12, yb), (6.12, ym - 0.21), TWIN, lw=1.5)
    bg.plot([3.16, 1.67], [yb, yb], color=TWIN, lw=1.5)
    arrow((1.67, yb), (1.67, ym - 0.5), TWIN, lw=1.5)
    bg.text(2.42, yb - 0.11, "weight updates", ha="center", va="top", fontsize=7.5,
            color=MUTED)
    bg.text(5.45, yb - 0.11, "error", ha="center", va="top", fontsize=7.5, color=MUTED)

    # key
    bg.plot([0.28, 0.5], [0.16, 0.16], color=INK, lw=1.5)
    bg.text(0.57, 0.16, "Forward: through the living cell", va="center", fontsize=7.5)
    bg.plot([2.55, 2.77], [0.16, 0.16], color=TWIN, lw=1.5)
    bg.text(2.84, 0.16, "Backward (training): through a model of it", va="center",
            fontsize=7.5)


TRIALS = (W, 3.6)


def trials(fig, r, letters=("",)):
    size = TRIALS
    letter(fig, size, 0.05, size[1] - 0.03, letters[0])
    x0, w, gap = 0.95, 1.85, 0.2
    for c, digit in enumerate(r["digits"]):
        x = x0 + c * (w + gap)
        m = r["label"] == c
        k = typical(r, m & (r["real"] == c))
        show_digit(axes_in(fig, size, x, 3.08, 0.42, 0.42), r["image"][k])
        spk = r["spikes"][m].sum(1).mean()
        fig.text((x + 0.5) / size[0], 3.35 / size[1], f"Digit {digit}", fontsize=8.5,
                 fontweight="bold", va="center")
        fig.text((x + 0.5) / size[0], 3.19 / size[1],
                 "no spikes" if spk == 0 else f"{spk:.1f} spikes per trial",
                 fontsize=7.5, color=MUTED, va="center")

        ax = axes_in(fig, size, x, 2.4, w, 0.56)
        draw_current(ax, r["I_pA"][k])
        ax.set(xlim=(0, 100), ylim=(-70, 300), yticks=[0, 200], xticks=[])
        ax.spines["bottom"].set_visible(False)
        if c == 0:
            ax.set_ylabel("Current\n(pA)")
        else:
            ax.set_yticklabels([])

        ax = axes_in(fig, size, x, 1.68, w, 0.62)
        ax.plot(t_ms, r["V_mV"][k], color=NEURON, lw=1.1)
        ax.set(xlim=(0, 100), ylim=(-110, 45), yticks=[-70, 0], xticks=[])
        ax.spines["bottom"].set_visible(False)
        if c == 0:
            ax.set_ylabel("Voltage\n(mV)")
        else:
            ax.set_yticklabels([])

        ax = axes_in(fig, size, x, 0.42, w, 1.14)
        rows, cols = np.nonzero(r["spikes"][m])
        ax.vlines(cols * DT, rows - 0.5, rows + 1.5, color=NEURON, lw=1.1)
        ax.set(xlim=(0, 100), ylim=(m.sum(), 0), yticks=[0, m.sum()], xticks=[0, 50, 100])
        ax.set_xlabel("Time from stimulus onset (ms)" if c == 1 else "")
        if c == 0:
            ax.set_ylabel("Trial")
        else:
            ax.set_yticklabels([])


SWAP = (W, 4.15)


def bars(ax, x, v, color, width):
    """Columns with the value on the cap."""
    for xi, vi in zip(x, v):
        ax.bar(xi, vi, width, color=color, lw=0)
        ax.annotate(f"{vi:.0f}", (xi, vi), (0, 2), textcoords="offset points",
                    ha="center", va="bottom", fontsize=7.5)


def percent_axis(ax, chance=None, label=True):
    ax.set(ylim=(0, 112), yticks=[0, 50, 100])
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.tick_params(axis="x", length=0)
    if chance:
        ax.axhline(chance, color=MUTED, lw=1.1, dashes=(5, 3.3), zorder=3)


def swap(fig, r3, r5, letters=("",) * 5):
    size = SWAP
    top = size[1] - 0.03
    title = lambda x, y, s: fig.text(x / size[0], y / size[1], s, fontsize=8.5,
                                     fontweight="bold", va="top")

    # a: calibration
    letter(fig, size, 0.05, top, letters[0])
    title(0.28, top - 0.01, "Calibrate the neuron for 5 s …")
    z = np.load(os.path.join(ROOT, "runs", "20261211_171225_cell_traces.npz"))
    ax = axes_in(fig, size, 0.28, 2.3, 1.85, 1.6)
    t = np.arange(z["V_mV"].shape[1]) * float(z["dt_ms"])
    shown = [-50, 0, 50, 100, 200]
    for j, a in enumerate(shown):
        v = z["V_mV"][np.flatnonzero(z["amps_pA"] == a)[0]]
        ax.plot(t, v + 62 * j, color=NEURON, lw=1.0)
        ax.annotate(f"{a:+d} pA".replace("-", "−") if a else "0 pA", (t[-1], np.median(v[-200:]) + 62 * j),
                    (4, 0), textcoords="offset points", va="center", fontsize=7,
                    color=MUTED)
    ax.axis("off")
    ax.set_xlim(0, 208)
    lo = ax.get_ylim()[0]
    ax.set_ylim(lo - 62, None)
    scalebar(ax, 4, lo - 42, dx=50, xt="50 ms")
    scalebar(ax, 4, lo - 42, dy=50, yt="50 mV")

    # b: the same current into both
    letter(fig, size, 2.72, top, letters[1])
    title(2.95, top - 0.01, "… then give a model neuron the same current")
    k = typical(r3, (r3["label"] == 0) & (r3["real"] == 0) & (r3["lif"] == 1))
    show_digit(axes_in(fig, size, 2.95, 3.36, 0.4, 0.4), r3["image"][k])
    xb, wb = 3.5, 2.1
    ax = axes_in(fig, size, xb, 3.4, wb, 0.36)
    draw_current(ax, r3["I_pA"][k])
    ax.set(xlim=(0, 100), ylim=(0, 260))
    ax.axis("off")
    fig.text((xb + wb + 0.1) / size[0], 3.58 / size[1], "injected current", fontsize=7.5,
             color=MUTED, va="center")
    for y0, V, col, name, says in (
            (2.9, r3["V_mV"][k], NEURON, "Living neuron", r3["real"][k]),
            (2.4, r3["V_lif"][k], MODEL, "Model neuron", r3["lif"][k])):
        ax = axes_in(fig, size, xb, y0, wb, 0.46)
        ax.plot(t_ms, V, color=col, lw=1.2)
        ax.set(xlim=(0, 100), ylim=(-80, 45))
        ax.axis("off")
        fig.text((xb + wb + 0.1) / size[0], (y0 + 0.3) / size[1], name, fontsize=8,
                 va="center")
        d = r3["digits"][says]
        fig.text((xb + wb + 0.1) / size[0], (y0 + 0.13) / size[1],
                 f"decoded as “{d}” " + ("(right)" if says == 0 else "(wrong)"),
                 fontsize=7.5, color=MUTED, va="center")

    # c: accuracy overall and per digit
    y1, h = 0.45, 1.42
    letter(fig, size, 0.05, 2.12, letters[2])
    title(0.28, 2.11, "Same score, opposite mistakes")
    ax = axes_in(fig, size, 0.55, y1, 2.75, h)
    groups = [np.ones(len(r3["y_img"]), bool)] + [r3["y_img"] == c for c in range(3)]
    x = np.array([0, 1.25, 2.25, 3.25])
    bars(ax, x - 0.19, [100 * r3["acc_real"][g].mean() for g in groups], NEURON, 0.35)
    bars(ax, x + 0.19, [100 * r3["acc_lif"][g].mean() for g in groups], MODEL, 0.35)
    percent_axis(ax, 100 / 3)
    ax.set(xlim=(-0.5, 3.75), xticks=x, ylabel="Correct (%)",
           xticklabels=["All"] + [f"Digit {d}" for d in r3["digits"]])

    # d: agreement
    letter(fig, size, 3.55, 2.12, letters[3])
    title(3.78, 2.11, "Not just neuron noise")
    ax = axes_in(fig, size, 4.05, y1, 1.25, h)
    for xi, v, col in ((0, r3["self"], NEURON), (1, r3["cross"], MODEL)):
        lo, hi = 100 * boot_ci(v)
        ax.bar(xi, 100 * v.mean(), 0.42, color=col, lw=0)
        ax.plot([xi, xi], [lo, hi], color=INK, lw=1.1, solid_capstyle="butt")
        ax.annotate(f"{100 * v.mean():.0f}", (xi, hi), (0, 2), textcoords="offset points",
                    ha="center", va="bottom", fontsize=7.5)
    percent_axis(ax)
    ax.set(xlim=(-0.55, 1.55), xticks=[0, 1], ylabel="Same answer (%)",
           xticklabels=["neuron vs\nitself", "neuron vs\nmodel"])

    # e: five digits
    letter(fig, size, 5.6, 2.12, letters[4])
    title(5.83, 2.11, "Five digits")
    ax = axes_in(fig, size, 6.1, y1, 0.75, h)
    bars(ax, [-0.28], [100 * r5["acc_real"].mean()], NEURON, 0.5)
    bars(ax, [0.28], [100 * r5["acc_lif"].mean()], MODEL, 0.5)
    percent_axis(ax, 20)
    ax.set(xlim=(-0.7, 0.7), xticks=[0], xticklabels=["All"], ylabel="Correct (%)")

    # key
    yk = 0.09 / size[1]
    for xk, col, s in ((0.55, NEURON, "Living neuron"), (1.6, MODEL, "Model neuron")):
        fig.add_artist(plt.Rectangle((xk / size[0], yk - 0.045 / size[1]), 0.1 / size[0],
                                     0.09 / size[1], color=col, lw=0,
                                     transform=fig.transSubfigure))
        fig.text((xk + 0.15) / size[0], yk, s, fontsize=7.5, va="center_baseline")
    fig.add_artist(plt.Line2D([2.6 / size[0], 2.82 / size[0]], [yk, yk], color=MUTED,
                              lw=1.1, dashes=(5, 3.3), transform=fig.transSubfigure))
    fig.text(2.89 / size[0], yk, "Chance (33%; 20% for five digits)", fontsize=7.5,
             va="center_baseline")


TRAINING = (W, 2.2)


def training(fig, r3, r5, letters=("", "")):
    size = TRAINING
    ep = np.arange(len(r3["test_acc"]))
    ax = axes_in(fig, size, 0.55, 0.45, 2.45, 1.4)
    letter(fig, size, 0.05, size[1] - 0.03, letters[0])
    ax.set_title("Accuracy on test images", loc="left", fontweight="bold", pad=8)
    for r, col, name in ((r3, INK, "3 digits"), (r5, "#8c8c8c", "5 digits")):
        a = 100 * np.array(r["test_acc"])
        ax.plot(ep, a, color=col, lw=1.6)
        ax.plot(0, a[0], "o", ms=5.5, mfc="white", mec=col, mew=1.4)
        ax.annotate(name, (ep[-1], a[-1]), (5, 0), textcoords="offset points",
                    va="center", fontsize=7.5)
    ax.set(ylim=(0, 105), yticks=[0, 50, 100], xlim=(-1, 30), xticks=[0, 10, 20, 30],
           xlabel="Epoch (0 = before training)", ylabel="Correct (%)")
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)

    ax = axes_in(fig, size, 4.2, 0.45, 2.45, 1.4)
    letter(fig, size, 3.7, size[1] - 0.03, letters[1])
    ax.set_title("Current the network sent (3 digits)", loc="left", fontweight="bold",
                 pad=8)
    for c, d in enumerate(r3["digits"]):
        y = r3["current"][:, c]
        ax.plot(ep, y, color=INK, lw=1.6)
        ax.axhline(y[0], color=PALE, lw=0.9, dashes=(4, 3), zorder=0)
        ax.plot(0, y[0], "o", ms=5.5, mfc="white", mec=INK, mew=1.4)
        ax.annotate(f"digit {d}", (ep[-1], y[-1]), (5, 0), textcoords="offset points",
                    va="center", fontsize=7.5)
    ax.set(ylim=(-60, 300), yticks=[0, 100, 200, 300], xlim=(-1, 30),
           xticks=[0, 10, 20, 30], xlabel="Epoch (0 = before training)",
           ylabel="Mean current (pA)")


# ---------------------------------------------------------------------------

def save(name, parts, title):
    """``parts``: [(draw function, size, args)], stacked top to bottom."""
    gap = 0.15
    H = sum(p[1][1] for p in parts) + gap * (len(parts) - 1)
    fig = plt.figure(figsize=(W, H), facecolor="white")
    heights = []
    for p in parts:
        heights += [p[1][1], gap]
    subs = fig.subfigures(len(heights[:-1]), 1, height_ratios=heights[:-1], hspace=0)
    for sub, (draw, _, args) in zip(np.atleast_1d(subs)[::2], parts):
        draw(sub, *args)
    out = os.path.join(HERE, name + ".svg")
    fig.savefig(out, metadata={"Title": title, "Date": None})
    plt.close(fig)
    print("wrote", os.path.relpath(out, ROOT))


def main():
    r3 = load_run("171552", "171521", "171225")
    r5 = load_run("172738", "172618", "172545")
    for name, r in (("3 digits", r3), ("5 digits", r5)):
        s = {k: f"{100 * r[k].mean():.1f}% [{', '.join(f'{100 * c:.0f}' for c in boot_ci(r[k]))}]"
             for k in ("acc_real", "acc_lif", "self", "cross")}
        print(f"{name}: {len(r['label'])} trials, {len(r['y_img'])} images", s)

    save("fig1_schematic", [(schematic, SCHEMATIC, (r3,))],
         "A living neuron inside an artificial network")
    save("fig2_trials", [(trials, TRIALS, (r3,))], "What the neuron does for each digit")
    save("fig3_swap", [(swap, SWAP, (r3, r5, "abcde"))],
         "Swapping the neuron for a model of it")
    save("fig4_training", [(training, TRAINING, (r3, r5, "ab"))], "Training on the rig")
    save("pitch_combined", [(schematic, SCHEMATIC, (r3, "a")), (trials, TRIALS, (r3, "b")),
                            (swap, SWAP, (r3, r5, "cdefg"))],
         "A living neuron inside an artificial network, and a model in its place")


if __name__ == "__main__":
    main()
