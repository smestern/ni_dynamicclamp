"""Calibrate the clamped cell with a current-step protocol.

Injects steps from ``--i-min`` to ``--i-max`` pA (each ``--stim-ms`` long,
after ``--settle-ms`` at 0 pA) through :class:`NiDAQClampLayer` and
measures:

    V_rest_mV           median pre-step baseline
    R_MOhm              input resistance, steady-state dV/I of the
                        hyperpolarizing steps (else the silent depolarizing ones)
    tau_ms              63% rise time of the largest hyperpolarizing step
    rheobase_pA         midpoint between the last silent and first spiking step
    ap_thresh_mV        median V where dV/dt first exceeds 10 mV/ms before the
                        first spike of each step
    ap_peak_mV          median peak of the first spike of each step
    spike_detect_mV     threshold + 0.35 * (peak - threshold): the onset detector
                        for training. All counts are recounted with it.
    fI_peak_pA          step with the most spikes in the first --window-ms
                        (lowest on a tie); depolarization block sets in above it
    rail_pA             suggested positive current rail (= fI_peak_pA, never
                        above --i-max); used by the spikes readout
    fI_slope_Hz_per_pA, tau_spk_ms
                        the twin's spike path, fitted to the windowed step
                        responses (fI_slope_linear_Hz_per_pA: plain linear fit)

Writes ``runs/<ts>_cell.json`` plus a figure. Pass the JSON to
``train_classifier.py`` / ``debug_plot.py`` with ``--cell``. It sets
the gradient twin, the bottleneck operating point (bias = rheobase) and
the spike threshold.

Run::

    cd snn-nidaq
    python calibrate_cell.py                    # dummy LIF (checks the analysis)
    python calibrate_cell.py --backend real     # the cell on the rig
    python calibrate_cell.py --from-traces runs/<ts>_cell_traces.npz   # re-analyse
"""
from __future__ import annotations

import argparse
import datetime
import json
import os

import numpy as np
import torch

import common
from ni_torch_layer import NiDAQClampLayer


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--backend", choices=tuple(common.PRESETS), default="dummy")
    p.add_argument("--i-min", type=float, default=-50.0)
    p.add_argument("--i-max", type=float, default=300.0)
    p.add_argument("--i-step", type=float, default=25.0)
    p.add_argument("--stim-ms", type=float, default=200.0)
    p.add_argument("--settle-ms", type=float, default=100.0)
    p.add_argument("--max-abs-pA", type=float, default=500.0,
                   help="Refuse steps larger than this (safety rail).")
    p.add_argument("--spike-thresh-mV", type=float, default=-20.0,
                   help="Candidate-onset threshold for the protocol. The JSON's "
                        "spike_detect_mV (used in training) is derived from the spikes.")
    p.add_argument("--window-ms", type=float, default=100.0,
                   help="Count window from step onset for the f-I peak, the suggested rail "
                        "and the twin fit. Match the classifier's trial length (default 100).")
    p.add_argument("--from-traces", type=str, default=None,
                   help="Re-analyse a saved runs/<ts>_cell_traces.npz (no cell needed); "
                        "writes <ts>_cell_reanalysed.json/.png next to it.")
    p.add_argument("--scalefactor-in", type=float, default=common.DEFAULTS["scalefactor_in"])
    p.add_argument("--scalefactor-out", type=float, default=common.DEFAULTS["scalefactor_out"])
    p.add_argument("--ai-chan", type=str, default=common.DEFAULTS["ai_chan"])
    p.add_argument("--ao-chan", type=str, default=common.DEFAULTS["ao_chan"])
    p.add_argument("--out-dir", type=str, default="runs")
    p.add_argument("--no-plot", action="store_true")
    return p.parse_args()


def _spike_peaks(v, onsets, dt_ms, max_ms=5.0):
    """Peak V of each candidate spike: max from its onset up to the next onset
    or ``max_ms``, whichever is first. Later spikes in a train rise slowly,
    so a fixed 2 ms window missed their peaks."""
    w = max(1, int(round(max_ms / dt_ms)))
    out = []
    for k, i in enumerate(onsets):
        end = min(i + w, len(v), onsets[k + 1] if k + 1 < len(onsets) else len(v))
        out.append(float(v[i:max(end, i + 1)].max()))
    return out


def analyse(amps, V_mV, S, base_mV, dt_ms, *, window_ms=100.0, refractory_ms=2.0,
            fit_twin=True):
    """Pure analysis of a step protocol.

    ``V_mV``: (T, n) raw membrane V; ``S``: (T, n) candidate onsets from the
    protocol threshold (e.g. -20 mV); ``amps``, ``base_mV``: (n,).

    Spike shape comes from the **first** spike of each step (always full
    height). The onset detector ``spike_detect_mV`` sits 35% of the way from
    AP threshold to peak, and every count below uses spikes **recounted**
    with that detector -- what the classifier will see. Counting at the
    protocol threshold also counted noise on the depolarization-block
    plateau (~-20 mV on the 2026-12-11 cells) as spikes.

    ``window_ms`` (the classifier's trial length) sets the count window for
    the f-I peak (``fI_peak_pA`` = most spikes, lowest step on a tie), the
    suggested positive rail ``rail_pA`` and the twin's spike fit.
    """
    from ni_torch_layer import detect_spikes
    amps = np.asarray(amps, dtype=np.float64)
    T, n = V_mV.shape
    stim_s = T * dt_ms / 1000.0
    n_ss = max(1, min(T // 4, int(round(50.0 / dt_ms))))     # last 50 ms
    dv_ss = V_mV[-n_ss:].mean(axis=0) - base_mV
    res = dict(V_rest_mV=float(np.median(base_mV)), R_MOhm=None, tau_ms=None,
               rheobase_pA=None, fI_slope_Hz_per_pA=None, fI_slope_linear_Hz_per_pA=None,
               tau_spk_ms=None, ap_thresh_mV=None, ap_peak_mV=None, spike_detect_mV=None,
               fI_peak_pA=None, rail_pA=None, count_window_ms=None)
    notes = []

    # --- spike shape from the first spike of every step with candidates ---
    thr, peaks = [], []
    look = int(round(3.0 / dt_ms))
    for j in range(n):
        on = np.flatnonzero(S[:, j])
        if not on.size:
            continue
        v = V_mV[:, j]
        i = on[0]
        peaks.append(_spike_peaks(v, on[:2], dt_ms)[0])
        lo = max(0, i - look)
        fast = np.flatnonzero(np.diff(v[lo:i + 1]) / dt_ms > 10.0)
        if fast.size:
            thr.append(v[lo + fast[0]])
    if peaks:
        res["ap_peak_mV"] = float(np.median(peaks))
    if thr:
        res["ap_thresh_mV"] = float(np.median(thr))
    if peaks and thr:
        res["spike_detect_mV"] = float(round(
            res["ap_thresh_mV"] + 0.35 * (res["ap_peak_mV"] - res["ap_thresh_mV"])))
        refr = max(1, int(round(refractory_ms / dt_ms)))
        S = np.stack([detect_spikes(V_mV[:, j], res["spike_detect_mV"], refr)
                      for j in range(n)], axis=1)
    elif peaks:
        notes.append("AP threshold not found: spikes counted at the protocol threshold")

    n_spk = S.sum(axis=0)
    rates = n_spk / stim_s
    nW = max(1, min(T, int(round(window_ms / dt_ms))))
    cw = S[:nW].sum(axis=0)
    res["count_window_ms"] = float(nW * dt_ms)

    # --- passive properties (silent steps) ---
    silent = (n_spk == 0) & (amps != 0)
    pick = silent & (amps < 0)
    if not pick.any():
        pick = silent
        notes.append("no hyperpolarizing steps: R from silent depolarizing steps")
    if pick.any():
        a, d = amps[pick], dv_ss[pick]
        res["R_MOhm"] = float((a @ d) / (a @ a) * 1000.0)       # mV/pA -> MOhm
    else:
        notes.append("no silent steps: R not measured")

    neg = np.flatnonzero(silent & (amps < 0))
    if neg.size:
        j = neg[np.argmin(amps[neg])]
        dv = V_mV[:, j] - base_mV[j]
        k = max(1, int(round(1.0 / dt_ms)))                    # 1 ms running mean
        dv = np.convolve(dv, np.ones(k) / k, mode="same")
        target = 0.632 * dv_ss[j]
        idx = np.flatnonzero(dv <= target)                     # negative step
        if idx.size:
            res["tau_ms"] = float(idx[0] * dt_ms)
    if res["tau_ms"] is None:
        notes.append("tau not measured (needs a silent hyperpolarizing step)")

    # --- excitability ---
    spiking = np.flatnonzero(n_spk > 0)
    if spiking.size:
        first = spiking[np.argmin(amps[spiking])]
        below = np.flatnonzero((n_spk == 0) & (amps < amps[first]))
        a0 = amps[below].max() if below.size else None
        res["rheobase_pA"] = float(amps[first] if a0 is None else 0.5 * (a0 + amps[first]))
        if spiking.size >= 2:
            res["fI_slope_linear_Hz_per_pA"] = float(
                np.polyfit(amps[spiking], rates[spiking], 1)[0])
            res["fI_slope_Hz_per_pA"] = res["fI_slope_linear_Hz_per_pA"]
        pos = np.flatnonzero(amps > 0)
        if cw[pos].max() > 0:
            best = cw[pos].max()
            res["fI_peak_pA"] = float(amps[pos][cw[pos] == best].min())
            res["rail_pA"] = res["fI_peak_pA"]
            if res["fI_peak_pA"] >= amps.max():
                notes.append(f"no depolarization block up to {amps.max():g} pA "
                             f"(rail_pA = the largest step)")
        if fit_twin and spiking.size >= 2:
            fit = _fit_twin(amps, S[:nW], dt_ms, res)
            if fit is not None:
                res["fI_slope_Hz_per_pA"], res["tau_spk_ms"] = fit
            else:
                notes.append("twin spike fit failed: linear f-I slope used, tau_spk unset")
    else:
        notes.append("no spikes in any step: rheobase/f-I/AP not measured "
                     "(raise --i-max or check --spike-thresh-mV)")

    raw = dict(amps_pA=amps.tolist(), dV_ss_mV=dv_ss.tolist(), rates_Hz=rates.tolist(),
               counts_window=cw.astype(int).tolist(), baseline_mV=base_mV.tolist())
    return res, raw, notes


def _fit_twin(amps, S_win, dt_ms, res, n_bins=10):
    """Fit the twin's spike slope and tau_spk to the windowed step responses
    (rheobase held at the measured value)."""
    from cell_twin import DEFAULT_TWIN, fit_spike_model
    T, n = S_win.shape
    Tk = (T // n_bins) * n_bins
    counts = S_win[:Tk].reshape(n_bins, Tk // n_bins, n).sum(axis=1).T
    I = np.tile(amps, (Tk, 1))
    params = dict(DEFAULT_TWIN, rheobase_pA=res["rheobase_pA"],
                  fI_slope_Hz_per_pA=max(res["fI_slope_Hz_per_pA"] or 0.2, 0.05),
                  tau_spk_ms=5.0, tau_ms=res["tau_ms"] or DEFAULT_TWIN["tau_ms"])
    new, _ = fit_spike_model(I, counts, dt_ms, params,
                             fit=("fI_slope_Hz_per_pA", "tau_spk_ms"),
                             min_trials=3, min_spikes=3)
    if new is None:
        return None
    return float(new["fI_slope_Hz_per_pA"]), float(new["tau_spk_ms"])


def plot(stem, amps, V_mV, dt_ms, res, raw, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    T = V_mV.shape[0]
    t = np.arange(T) * dt_ms
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    for j in range(len(amps)):
        ax[0].plot(t, V_mV[:, j], lw=0.5, color=plt.cm.viridis(j / max(1, len(amps) - 1)))
    if res.get("spike_detect_mV") is not None:
        ax[0].axhline(res["spike_detect_mV"], color="r", ls=":", lw=0.8,
                      label=f"detect {res['spike_detect_mV']:.0f} mV")
        ax[0].legend(fontsize=8)
    ax[0].set(xlabel="t (ms)", ylabel="V (mV)", title="step responses")
    ax[1].plot(amps, raw["dV_ss_mV"], "o-", ms=3)
    if res["R_MOhm"]:
        ax[1].plot(amps, amps * res["R_MOhm"] / 1000.0, "k--", lw=0.8,
                   label=f"R = {res['R_MOhm']:.0f} MOhm")
        ax[1].legend(fontsize=8)
    ax[1].set(xlabel="I (pA)", ylabel="steady dV (mV)", title="I-V")
    ax[2].plot(amps, raw["rates_Hz"], "o-", ms=3, label="whole step")
    win = res.get("count_window_ms") or 0
    if win:
        ax[2].plot(amps, np.asarray(raw["counts_window"]) / (win / 1000.0), "s-", ms=3,
                   label=f"first {win:.0f} ms")
    if res["rheobase_pA"] is not None:
        ax[2].axvline(res["rheobase_pA"], color="k", ls=":", lw=0.8,
                      label=f"rheobase {res['rheobase_pA']:.0f} pA")
    if res.get("rail_pA") is not None:
        ax[2].axvline(res["rail_pA"], color="r", ls="--", lw=0.8,
                      label=f"rail {res['rail_pA']:.0f} pA (f-I peak)")
    ax[2].legend(fontsize=7)
    ax[2].set(xlabel="I (pA)", ylabel="rate (Hz)", title="f-I (recounted)")
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(stem + ".png", dpi=110)
    print(f"[save] {stem}.png")


def report(res, notes):
    for k, v in res.items():
        print(f"  {k:26s} {('%.3g' % v) if v is not None else '--'}")
    for n in notes:
        print(f"  note: {n}")


def write_json(stem, res, raw, notes, **meta):
    with open(stem + ".json", "w") as f:
        json.dump(dict(res, notes=notes, **meta, raw=raw), f, indent=2)
    print(f"[save] {stem}.json")


def reanalyse(args):
    """``--from-traces``: re-run the analysis on a saved protocol, no cell needed."""
    from ni_torch_layer import detect_spikes
    path = args.from_traces
    d = np.load(path)
    V_mV = d["V_mV"].T.astype(np.float64)                     # (T, n)
    amps = d["amps_pA"].astype(np.float64)
    base = d["baseline_mV"].astype(np.float64)
    dt = float(d["dt_ms"])
    refr = max(1, int(round(2.0 / dt)))
    S = np.stack([detect_spikes(V_mV[:, j], args.spike_thresh_mV, refr)
                  for j in range(V_mV.shape[1])], axis=1)
    res, raw, notes = analyse(amps, V_mV, S, base, dt, window_ms=args.window_ms)
    report(res, notes)
    stem = path[:-len("_traces.npz")] if path.endswith("_traces.npz") else path[:-4]
    meta = {}
    if os.path.exists(stem + ".json"):
        with open(stem + ".json") as f:
            old = json.load(f)
        meta = {k: old[k] for k in ("backend", "created", "protocol") if k in old}
    stem += "_reanalysed"
    write_json(stem, res, raw, notes, reanalysed_from=path,
               reanalysed=datetime.datetime.now().strftime("%Y%m%d_%H%M%S"), **meta)
    if not args.no_plot:
        plot(stem, amps, V_mV, dt, res, raw, f"cell calibration (re-analysed)  {stem}")


def main():
    args = parse_args()
    if args.from_traces:
        return reanalyse(args)
    amps = np.arange(args.i_min, args.i_max + 0.5 * args.i_step, args.i_step)
    if np.abs(amps).max() > args.max_abs_pA:
        raise SystemExit(f"step amplitudes exceed --max-abs-pA={args.max_abs_pA}")
    dt = common.DT_MS
    T = int(round(args.stim_ms / dt))
    print(f"[protocol] {len(amps)} steps {amps[0]:g}..{amps[-1]:g} pA, "
          f"{args.stim_ms:g} ms each after {args.settle_ms:g} ms at 0 pA "
          f"({len(amps) * (args.stim_ms + args.settle_ms) / 1000:.1f} s of cell time)")

    clamp = NiDAQClampLayer(
        dt_ms=dt, scalefactor_in=args.scalefactor_in, scalefactor_out=args.scalefactor_out,
        runtime=max(2.0, 1.5 * len(amps) * (args.stim_ms + args.settle_ms) / 1000),
        ai_chan=args.ai_chan, ao_chan=args.ao_chan, spike_thresh_mV=args.spike_thresh_mV,
        settle_ms=args.settle_ms, grad_mode="detach", use_dummy=args.backend == "dummy")
    print(f"[daq] backend={clamp.backend_name}")
    try:
        I = torch.from_numpy(np.tile(amps, (T, 1)))
        with torch.no_grad():
            out = clamp(I)
    finally:
        clamp.close()

    V_mV = out.V.numpy() * 1e3
    S = out.spikes.numpy()
    base_mV = out.baseline.numpy() * 1e3
    res, raw, notes = analyse(amps, V_mV, S, base_mV, dt, window_ms=args.window_ms)
    report(res, notes)

    ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    out_dir = common.out_dir(args.out_dir)
    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.join(out_dir, f"{ts}_cell")
    write_json(stem, res, raw, notes, backend=args.backend, created=ts,
               protocol=dict(i_min=args.i_min, i_max=args.i_max, i_step=args.i_step,
                             stim_ms=args.stim_ms, settle_ms=args.settle_ms))
    np.savez_compressed(stem + "_traces.npz", V_mV=V_mV.T.astype(np.float32),
                        spikes=S.T.astype(np.uint8), baseline_mV=base_mV.astype(np.float32),
                        amps_pA=np.asarray(amps, dtype=np.float32), dt_ms=dt)
    print(f"[save] {stem}_traces.npz  (one row per step)")
    if not args.no_plot:
        plot(stem, amps, V_mV, dt, res, raw, f"cell calibration [{clamp.backend_name}]  {ts}")


if __name__ == "__main__":
    main()
