"""SVG figures 1 to 4 and the combined one, from the 2026-12-17 rig recordings.

    python figures/make_pitch_figures.py            # writes figures/*.svg

Everything is computed from the recordings in ``runs/`` (not in git). Nothing
touches the DAQ: the model neuron is the LIF in ``ni_torch_dummy``, set from
the ~5 s calibration by ``common.lif_from_cell``. The examples come from neuron C
(5 digits, timed current). The 2026-12-11 version is in git (``bde77df``).

Text stays text in the SVGs (Arial/Helvetica), so labels can be edited in
Inkscape or Illustrator.
"""
import argparse
import json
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
import compare_on_cell as cc  # noqa: E402
import ni_torch_dummy as dummy  # noqa: E402
from ni_torch_layer import detect_spikes  # noqa: E402

# One colour per thing, the same in every figure.
NEURON = "#257de0"      # the living neuron
MODEL = "#f47230"       # the integrate-and-fire stand-in (swap test)
TWIN = "#00b894"        # the differentiable model used for gradients
INK, MUTED, GRID, PALE = "#191919", "#666666", "#e3e3e3", "#c4c4c4"

W = 7.2                 # figure width, inches (183 mm, a full journal page)
DT = 0.1                # DAQ step, ms

# Runs of 2026-12-17: neuron -> recording.
THREE = {"A": "20261217_173901", "B": "20261217_190637", "D": "20261217_222037"}
FIVE = {"B": "20261217_195038", "C": "20261217_204358", "D": "20261217_221030"}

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

def load_raw(ts):
    d = dict(np.load(os.path.join(ROOT, "runs", f"{ts}_compare_traces.npz")))
    d["config"] = json.loads(str(d["config"]))
    return d


def load_run(ts):
    """Final test of the network that learned through the neuron, and the swap
    test: its currents into the LIF, read by the same decoder."""
    d = load_raw(ts)
    cfg = d["config"]
    final, rep = ((d["phase"] == k) & (d["arm"] == 0) for k in (2, 3))
    r = {k: d[k][final] for k in ("I_pA", "V_mV", "spikes", "label", "image")}
    r.update(digits=list(cfg["digits"]), real=d["pred"][final], cfg=cfg)
    cell = common.load_cell(os.path.join(ROOT, cfg["cell"]))
    clamp = cc.stand_in_clamp(argparse.Namespace(**cfg), cell)
    try:
        net = cc.build_net(cfg, clamp)
        path = os.path.join(ROOT, "runs", f"{ts}_compare_nets.pt")
        net.load_state_dict(torch.load(path, map_location="cpu")["neuron"])

        def model(I):
            with torch.no_grad():
                o = clamp(torch.tensor(I).T)
                return o.V.numpy().T * 1e3, net.head(net.features(o)).argmax(1).numpy()
        r["V_lif"], r["lif"] = model(r["I_pA"])
        rep_lif = model(d["I_pA"][rep])[1]
    finally:
        clamp.close()
    r["ok_real"], r["ok_lif"] = (1.0 * (r[k] == r["label"]) for k in ("real", "lif"))
    # The same current several times: agreement per current.
    item, pred = d["item"][rep], d["pred"][rep]
    r["self"], r["cross"] = [], []
    for i in np.unique(item):
        a, b = pred[item == i], rep_lif[item == i]
        r["self"].append((a[:, None] == a[None])[np.triu_indices(len(a), 1)].mean())
        r["cross"].append((a == b).mean())
    r["self"], r["cross"] = np.array(r["self"]), np.array(r["cross"])
    return r


def learning(ts, width=150):
    """Accuracy on new training images, each answered before the network learned
    from it, in blocks of ``width`` trials: ``(trials, neuron, decoder only)``.
    Stops where the neuron was lost."""
    d = load_raw(ts)
    train = d["phase"] == 0
    lost = d["epoch"][train & (d["baseline_mV"] > -55)]
    # A single depolarized trial is not a lost neuron; ten in a row are.
    end = d["epoch"][train].max() + d["config"]["batch_size"]   # "epoch" = trials seen before
    for e in np.unique(lost):
        m = train & (d["epoch"] >= e) & (d["epoch"] < e + 20)
        if np.median(d["baseline_mV"][m]) > -55:
            end = e
            break
    edges = np.arange(0, end + 1, width)
    acc = [[np.mean((d["pred"] == d["label"])[train & (d["arm"] == a) & (d["epoch"] >= lo)
                                               & (d["epoch"] < lo + width)])
            for lo in edges[:-1]] for a in (0, 1)]
    return edges[:-1] + width / 2, *np.array(acc)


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


def times(r):
    return np.arange(r["I_pA"].shape[1]) * DT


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
    k = typical(r, (r["label"] == 0) & (r["real"] == 0))
    t, T = times(r), r["I_pA"].shape[1] * DT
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
    cols = [(1.36, 6), (1.92, 7)]
    pos = [[(x, ym + (j - (n - 1) / 2) * 0.145) for j in range(n)] for x, n in cols]
    for p in pos[0]:
        for q in pos[1]:
            bg.plot(*zip(p, q), color=GRID, lw=0.6, zorder=1)
    for k_layer, layer in enumerate(pos):
        for j, p in enumerate(layer):                   # one in five is inhibitory
            fc = INK if k_layer and j in (2,) else "white"
            bg.add_patch(Circle(p, 0.05, fc=fc, ec=INK, lw=1, zorder=2))
    label(1.67, "Spiking network", f"{r['cfg']['num_hidden']} neurons")
    arrow((2.12, ym), (2.34, ym))

    # current
    ax = axes_in(fig, size, 2.38, ym - 0.3, 0.78, 0.6)
    ax.plot(t, r["I_pA"][k], color=INK, lw=1.2)
    ax.axhline(0, color=PALE, lw=0.8, zorder=0)
    ax.set(xlim=(-2, T + 2), ylim=(-85, 190))
    ax.axis("off")
    bg.text(2.40, ym - 0.14, "0 pA", ha="left", va="top", fontsize=6.5, color=MUTED)
    label(2.77, "Current", f"synaptic, {T:.0f} ms")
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
    ax.plot(t, r["V_mV"][k], color=NEURON, lw=1.2)
    ax.set(xlim=(-2, T + 2), ylim=(-85, 45))
    ax.axis("off")
    label(5.09, "Spikes", "the only output used")
    arrow((5.56, ym), (5.78, ym))

    # decoder and answer
    bg.add_patch(FancyBboxPatch((5.84, ym - 0.17), 0.56, 0.34, fc="white", ec=INK, lw=1,
                                boxstyle="round,pad=0,rounding_size=0.06"))
    label(6.12, "Decoder", "spiking network")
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
    n, gap = len(r["digits"]), 0.14
    x0, t, T = 0.72, times(r), r["I_pA"].shape[1] * DT
    w = (W - x0 - 0.1 - (n - 1) * gap) / n
    for c, digit in enumerate(r["digits"]):
        x = x0 + c * (w + gap)
        m = r["label"] == c
        k = typical(r, m & (r["real"] == c))
        show_digit(axes_in(fig, size, x, 3.08, 0.42, 0.42), r["image"][k])
        spk = r["spikes"][m].sum(1).mean()
        fig.text((x + 0.5) / size[0], 3.35 / size[1], f"Digit {digit}", fontsize=8.5,
                 fontweight="bold", va="center")
        fig.text((x + 0.5) / size[0], 3.19 / size[1],
                 f"{spk:.1f} spikes",
                 fontsize=7.5, color=MUTED, va="center")

        ax = axes_in(fig, size, x, 2.4, w, 0.56)
        ax.axhline(0, color=GRID, lw=0.8)
        ax.plot(t, r["I_pA"][k], color=INK, lw=1.1)
        ax.set(xlim=(0, T), ylim=(-80, 190), yticks=[0, 150], xticks=[])
        ax.spines["bottom"].set_visible(False)
        if c == 0:
            ax.set_ylabel("Current\n(pA)")
        else:
            ax.set_yticklabels([])

        ax = axes_in(fig, size, x, 1.68, w, 0.62)
        ax.plot(t, r["V_mV"][k], color=NEURON, lw=1.1)
        ax.set(xlim=(0, T), ylim=(-100, 45), yticks=[-70, 0], xticks=[])
        ax.spines["bottom"].set_visible(False)
        if c == 0:
            ax.set_ylabel("Voltage\n(mV)")
        else:
            ax.set_yticklabels([])

        ax = axes_in(fig, size, x, 0.42, w, 1.14)
        rows, cols = np.nonzero(r["spikes"][m])
        ax.vlines(cols * DT, rows, rows + 1, color=NEURON, lw=1.1)
        ax.set(xlim=(0, T), ylim=(m.sum(), 0), yticks=[0, m.sum()], xticks=[0, 50, 100])
        ax.set_xlabel("Time (ms)")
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


def swap(fig, r, cells, letters=("",) * 5):
    size = SWAP
    top = size[1] - 0.03
    title = lambda x, y, s: fig.text(x / size[0], y / size[1], s, fontsize=8.5,
                                     fontweight="bold", va="top")

    # a: calibration
    letter(fig, size, 0.05, top, letters[0])
    title(0.28, top - 0.01, "Calibrate the neuron for 5 s …")
    z = np.load(os.path.join(ROOT, "runs", os.path.basename(r["cfg"]["cell"]).replace(".json", "_traces.npz")))
    ax = axes_in(fig, size, 0.28, 2.3, 1.85, 1.6)
    t = np.arange(z["V_mV"].shape[1]) * float(z["dt_ms"])
    shown = [-50, 0, 50, 100, 200]
    for j, a in enumerate(shown):
        v = z["V_mV"][np.flatnonzero(z["amps_pA"] == a)[0]]
        ax.plot(t, v + 70 * j, color=NEURON, lw=1.0)
        ax.annotate(f"{a:+d} pA".replace("-", "−") if a else "0 pA", (t[-1], np.median(v[-200:]) + 70 * j),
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
    better = [np.sum((r["label"] == c) & (r["real"] == c) & (r["lif"] != c))
              for c in range(len(r["digits"]))]
    c = int(np.argmax(better))                          # the digit where the swap costs most
    k = typical(r, (r["label"] == c) & (r["real"] == c) & (r["lif"] != c))
    t, T = times(r), r["I_pA"].shape[1] * DT
    show_digit(axes_in(fig, size, 2.95, 3.36, 0.4, 0.4), r["image"][k])
    xb, wb = 3.5, 2.1
    ax = axes_in(fig, size, xb, 3.4, wb, 0.36)
    ax.axhline(0, color=GRID, lw=0.8)
    ax.plot(t, r["I_pA"][k], color=INK, lw=1.2)
    ax.set(xlim=(0, T), ylim=(-80, 190))
    ax.axis("off")
    fig.text((xb + wb + 0.1) / size[0], 3.58 / size[1], "injected current", fontsize=7.5,
             color=MUTED, va="center")
    for y0, V, col, name, says in (
            (2.9, r["V_mV"][k], NEURON, "Living neuron", r["real"][k]),
            (2.4, r["V_lif"][k], MODEL, "Model neuron", r["lif"][k])):
        ax = axes_in(fig, size, xb, y0, wb, 0.46)
        ax.plot(t, V, color=col, lw=1.2)
        ax.set(xlim=(0, T), ylim=(-95, 45))
        ax.axis("off")
        fig.text((xb + wb + 0.1) / size[0], (y0 + 0.3) / size[1], name, fontsize=8,
                 va="center")
        d = r["digits"][says]
        fig.text((xb + wb + 0.1) / size[0], (y0 + 0.13) / size[1],
                 f"decoded as “{d}” " + ("(right)" if says == c else "(wrong)"),
                 fontsize=7.5, color=MUTED, va="center")

    # c: accuracy overall and per digit
    y1, h = 0.6, 1.27
    letter(fig, size, 0.05, 2.12, letters[2])
    title(0.28, 2.11, "Neuron C: more right answers than the model")
    ax = axes_in(fig, size, 0.5, y1, 3.05, h)
    n = len(r["digits"])
    groups = [np.ones(len(r["label"]), bool)] + [r["label"] == c for c in range(n)]
    x = np.r_[0, 1.25 + np.arange(n)]
    bars(ax, x - 0.2, [100 * r["ok_real"][g].mean() for g in groups], NEURON, 0.37)
    bars(ax, x + 0.2, [100 * r["ok_lif"][g].mean() for g in groups], MODEL, 0.37)
    percent_axis(ax, 100 / n)
    ax.set(xlim=(-0.5, n + 0.75), xticks=x, ylabel="Correct (%)",
           xticklabels=["All"] + [f"{d}" for d in r["digits"]], xlabel="Digit")

    # d: agreement
    letter(fig, size, 3.72, 2.12, letters[3])
    title(3.95, 2.11, "Not just noise")
    ax = axes_in(fig, size, 4.2, y1, 1.05, h)
    for xi, v, col in ((0, r["self"], NEURON), (1, r["cross"], MODEL)):
        lo, hi = 100 * boot_ci(v)
        ax.bar(xi, 100 * v.mean(), 0.42, color=col, lw=0)
        ax.plot([xi, xi], [lo, hi], color=INK, lw=1.1, solid_capstyle="butt")
        ax.annotate(f"{100 * v.mean():.0f}", (xi, hi), (0, 2), textcoords="offset points",
                    ha="center", va="bottom", fontsize=7.5)
    percent_axis(ax)
    ax.set(xlim=(-0.55, 1.55), xticks=[0, 1], ylabel="Same answer (%)",
           xticklabels=["neuron vs\nitself", "neuron vs\nmodel"])

    # e: every neuron
    letter(fig, size, 5.4, 2.12, letters[4])
    title(5.63, 2.11, "All three neurons")
    ax = axes_in(fig, size, 5.85, y1, 1.28, h)
    x = np.arange(len(cells))
    bars(ax, x - 0.2, [100 * q["ok_real"].mean() for q in cells.values()], NEURON, 0.37)
    bars(ax, x + 0.2, [100 * q["ok_lif"].mean() for q in cells.values()], MODEL, 0.37)
    percent_axis(ax, 20)
    ax.set(xlim=(-0.5, len(cells) - 0.5), xticks=x, xticklabels=list(cells), xlabel="Neuron")

    # key
    yk = 0.09 / size[1]
    for xk, col, s in ((0.55, NEURON, "Living neuron"), (1.6, MODEL, "Model neuron")):
        fig.add_artist(plt.Rectangle((xk / size[0], yk - 0.045 / size[1]), 0.1 / size[0],
                                     0.09 / size[1], color=col, lw=0,
                                     transform=fig.transSubfigure))
        fig.text((xk + 0.15) / size[0], yk, s, fontsize=7.5, va="center_baseline")
    fig.add_artist(plt.Line2D([2.6 / size[0], 2.82 / size[0]], [yk, yk], color=MUTED,
                              lw=1.1, dashes=(5, 3.3), transform=fig.transSubfigure))
    fig.text(2.89 / size[0], yk, "Chance (20%)", fontsize=7.5,
             va="center_baseline")


TRAINING = (W, 3.8)


def training(fig, r, letters=("",) * 3):
    size = TRAINING
    for x0, runs, n, l, text in ((0.55, THREE, 3, letters[0], "3 digits, steady current"),
                                 (4.2, FIVE, 5, letters[1], "5 digits, timed current")):
        ax = axes_in(fig, size, x0, 2.25, 2.45, 1.25)
        letter(fig, size, x0 - 0.5, size[1] - 0.03, l)
        ax.set_title(f"Learning from scratch: {text}", loc="left", fontweight="bold", pad=8)
        ends = []
        for name, ts in runs.items():
            t, neuron, control = learning(ts)
            ax.plot(t, 100 * control, color="#a3a3a3", lw=1.2)
            ax.plot(t, 100 * neuron, color=NEURON, lw=1.5)
            ends.append([100 * neuron[-1], t[-1], name])
        ends.sort()
        for i, (y, t, name) in enumerate(ends):
            # keep labels that sit side by side at least 9 points of accuracy apart
            y_text = max([y] + [e[3] + 9 for e in ends[:i] if abs(t - e[1]) < 100])
            ends[i].append(y_text)
            ax.annotate(name, (t, y), (t + 25, y_text), textcoords="data", va="center",
                        fontsize=7.5, color=NEURON)
        ax.axhline(100 / n, color=MUTED, lw=1.1, dashes=(5, 3.3), zorder=0)
        ax.set(ylim=(0, 105), yticks=[0, 50, 100], xlim=(0, 1600 if n == 3 else 960),
               xlabel="Training trials", ylabel="Correct (%)",
               xticks=[0, 500, 1000, 1500] if n == 3 else [0, 300, 600, 900])
        ax.yaxis.grid(True, color=GRID, lw=0.8)
        ax.set_axisbelow(True)
    for x, col, s in ((0.55, NEURON, "learns through the neuron (A to D)"),
                      (2.75, "#a3a3a3", "only the decoder learns")):
        fig.add_artist(plt.Line2D([x / size[0], (x + 0.2) / size[0]], [1.78 / size[1]] * 2,
                                  color=col, lw=1.6, transform=fig.transSubfigure))
        fig.text((x + 0.27) / size[0], 1.78 / size[1], s, fontsize=7.5, va="center")
    fig.add_artist(plt.Line2D([4.35 / size[0], 4.57 / size[0]], [1.78 / size[1]] * 2, color=MUTED,
                              lw=1.1, dashes=(5, 3.3), transform=fig.transSubfigure))
    fig.text(4.64 / size[0], 1.78 / size[1], "chance", fontsize=7.5, va="center")

    # c: the current for each digit, early and late in training
    letter(fig, size, 0.05, 1.55, letters[2])
    fig.text(0.28 / size[0], 1.54 / size[1], "The current sent to neuron C, at the start "
             "(grey) and at the end (black) of training", fontsize=8.5, fontweight="bold", va="top")
    d = load_raw(FIVE["C"])
    train = (d["phase"] == 0) & (d["arm"] == 0)
    last = d["epoch"][train].max()
    early, late = train & (d["epoch"] < 100), train & (d["epoch"] > last - 100)
    n, gap = len(r["digits"]), 0.14
    w, t = (W - 0.82 - (n - 1) * gap) / n, times(r)
    for c, g in enumerate(r["digits"]):
        ax = axes_in(fig, size, 0.72 + c * (w + gap), 0.45, w, 0.72)
        ax.axhline(0, color=GRID, lw=0.8)
        for m, col, lw in ((early, PALE, 1.4), (late, INK, 1.4)):
            ax.plot(t, d["I_pA"][m & (d["label"] == c)].mean(0), color=col, lw=lw)
        ax.set(xlim=(0, t[-1]), ylim=(-80, 190), yticks=[0, 150], xticks=[0, 50, 100],
               xlabel="Time (ms)")
        ax.annotate(f"Digit {g}", (1, 1), (0, 1), xycoords="axes fraction",
                    textcoords="offset points", ha="right", va="bottom", fontsize=7.5)
        if c == 0:
            ax.set_ylabel("Current (pA)")
        else:
            ax.set_yticklabels([])


# ---------------------------------------------------------------------------

def save(name, parts, title, png=None):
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
    if png:
        fig.savefig(os.path.join(png, name + ".png"), dpi=150)
    plt.close(fig)
    print("wrote", os.path.relpath(out, ROOT))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--png-dir", default=None, help="Also write PNG previews here.")
    png = p.parse_args().png_dir
    torch.set_num_threads(2)
    cells = {c: load_run(ts) for c, ts in FIVE.items()}
    r = cells["C"]
    for c, q in cells.items():
        s = {k: f"{100 * q[k].mean():.1f}% [{', '.join(f'{100 * v:.0f}' for v in boot_ci(q[k]))}]"
             for k in ("ok_real", "ok_lif", "self", "cross")}
        print(f"neuron {c}: {len(q['label'])} images", s)
    for c, ts in [*THREE.items(), *FIVE.items()]:
        t, a, b = learning(ts)
        print(f"learning {ts} neuron {c}: through", (100 * a).round().astype(int).tolist(),
              "decoder only", (100 * b).round().astype(int).tolist())

    for name, parts, title in (
            ("fig1_schematic", [(schematic, SCHEMATIC, (r,))],
             "A living neuron inside a spiking network"),
            ("fig2_trials", [(trials, TRIALS, (r,))], "What the neuron does for each digit"),
            ("fig3_swap", [(swap, SWAP, (r, cells, "abcde"))],
             "Swapping the neuron for a model of it"),
            ("fig4_training", [(training, TRAINING, (r, "abc"))], "Learning from scratch"),
            ("pitch_combined", [(schematic, SCHEMATIC, (r, "a")), (trials, TRIALS, (r, "b")),
                                (swap, SWAP, (r, cells, "cdefg"))],
             "A living neuron inside a spiking network, and a model in its place")):
        save(name, parts, title, png)


if __name__ == "__main__":
    main()
