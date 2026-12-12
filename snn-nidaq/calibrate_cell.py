"""Calibrate the clamped cell with a current-step protocol.

Injects steps from ``--i-min`` to ``--i-max`` pA (each ``--stim-ms`` long,
after ``--settle-ms`` at 0 pA) through :class:`NiDAQClampLayer` and
measures:

    V_rest_mV           median pre-step baseline
    R_MOhm              input resistance, steady-state dV/I of the
                        hyperpolarizing steps (else the silent depolarizing ones)
    tau_ms              63% rise time of the largest hyperpolarizing step
    rheobase_pA         midpoint between the last silent and first spiking step
    fI_slope_Hz_per_pA  linear fit of firing rate vs current over spiking steps
    ap_thresh_mV        median V where dV/dt first exceeds 10 mV/ms before each spike
    ap_peak_mV          median spike peak
    spike_detect_mV     midpoint of threshold and peak (onset detector setting)

Writes ``runs/<ts>_cell.json`` plus a figure. Pass the JSON to
``train_classifier.py`` / ``debug_plot.py`` with ``--cell``. It sets
the gradient twin, the bottleneck operating point (bias = rheobase) and
the spike threshold.

Run::

    cd snn-nidaq
    python calibrate_cell.py                    # dummy LIF (checks the analysis)
    python calibrate_cell.py --backend real     # the cell on the rig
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
                   help="Onset detector threshold used during calibration.")
    p.add_argument("--scalefactor-in", type=float, default=common.DEFAULTS["scalefactor_in"])
    p.add_argument("--scalefactor-out", type=float, default=common.DEFAULTS["scalefactor_out"])
    p.add_argument("--ai-chan", type=str, default=common.DEFAULTS["ai_chan"])
    p.add_argument("--ao-chan", type=str, default=common.DEFAULTS["ao_chan"])
    p.add_argument("--out-dir", type=str, default="runs")
    p.add_argument("--no-plot", action="store_true")
    return p.parse_args()


def analyse(amps, V_mV, S, base_mV, dt_ms):
    """Pure analysis of a step protocol. V_mV, S: (T, n); amps, base_mV: (n,)."""
    T = V_mV.shape[0]
    stim_s = T * dt_ms / 1000.0
    n_ss = max(1, min(T // 4, int(round(50.0 / dt_ms))))     # last 50 ms
    dv_ss = V_mV[-n_ss:].mean(axis=0) - base_mV
    n_spk = S.sum(axis=0)
    rates = n_spk / stim_s
    res = dict(V_rest_mV=float(np.median(base_mV)), R_MOhm=None, tau_ms=None,
               rheobase_pA=None, fI_slope_Hz_per_pA=None, ap_thresh_mV=None,
               ap_peak_mV=None, spike_detect_mV=None)
    notes = []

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

    spiking = np.flatnonzero(n_spk > 0)
    if spiking.size:
        first = spiking[np.argmin(amps[spiking])]
        below = np.flatnonzero((n_spk == 0) & (amps < amps[first]))
        a0 = amps[below].max() if below.size else None
        res["rheobase_pA"] = float(amps[first] if a0 is None else 0.5 * (a0 + amps[first]))
        if spiking.size >= 2:
            res["fI_slope_Hz_per_pA"] = float(np.polyfit(amps[spiking], rates[spiking], 1)[0])
        thr, peaks = [], []
        look = int(round(3.0 / dt_ms))
        after = int(round(2.0 / dt_ms))
        for j in spiking:
            v = V_mV[:, j]
            dvdt = np.diff(v) / dt_ms                          # mV/ms
            for i in np.flatnonzero(S[:, j]):
                lo = max(0, i - look)
                fast = np.flatnonzero(dvdt[lo:i] > 10.0)
                if fast.size:
                    thr.append(v[lo + fast[0]])
                peaks.append(v[i:i + after].max())
        if thr:
            res["ap_thresh_mV"] = float(np.median(thr))
        res["ap_peak_mV"] = float(np.median(peaks))
        if res["ap_thresh_mV"] is not None:
            res["spike_detect_mV"] = float(round(0.5 * (res["ap_thresh_mV"] + res["ap_peak_mV"])))
    else:
        notes.append("no spikes in any step: rheobase/f-I/AP not measured "
                     "(raise --i-max or check --spike-thresh-mV)")

    raw = dict(amps_pA=amps.tolist(), dV_ss_mV=dv_ss.tolist(), rates_Hz=rates.tolist(),
               baseline_mV=base_mV.tolist())
    return res, raw, notes


def main():
    args = parse_args()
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
    res, raw, notes = analyse(amps, V_mV, S, base_mV, dt)

    for k, v in res.items():
        print(f"  {k:20s} {('%.3g' % v) if v is not None else '--'}")
    for n in notes:
        print(f"  note: {n}")

    ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    out_dir = common.out_dir(args.out_dir)
    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.join(out_dir, f"{ts}_cell")
    payload = dict(res, backend=args.backend, created=ts, notes=notes,
                   protocol=dict(i_min=args.i_min, i_max=args.i_max, i_step=args.i_step,
                                 stim_ms=args.stim_ms, settle_ms=args.settle_ms),
                   raw=raw)
    with open(stem + ".json", "w") as f:
        json.dump(payload, f, indent=2)
    print(f"[save] {stem}.json")
    np.savez_compressed(stem + "_traces.npz", V_mV=V_mV.T.astype(np.float32),
                        spikes=S.T.astype(np.uint8), baseline_mV=base_mV.astype(np.float32),
                        amps_pA=np.asarray(amps, dtype=np.float32), dt_ms=dt)
    print(f"[save] {stem}_traces.npz  (one row per step)")

    if not args.no_plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        t = np.arange(T) * dt
        fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
        for j in range(len(amps)):
            ax[0].plot(t, V_mV[:, j], lw=0.5, color=plt.cm.viridis(j / max(1, len(amps) - 1)))
        ax[0].set(xlabel="t (ms)", ylabel="V (mV)", title="step responses")
        ax[1].plot(amps, raw["dV_ss_mV"], "o-", ms=3)
        if res["R_MOhm"]:
            ax[1].plot(amps, amps * res["R_MOhm"] / 1000.0, "k--", lw=0.8,
                       label=f"R = {res['R_MOhm']:.0f} MOhm")
            ax[1].legend(fontsize=8)
        ax[1].set(xlabel="I (pA)", ylabel="steady dV (mV)", title="I-V")
        ax[2].plot(amps, raw["rates_Hz"], "o-", ms=3)
        if res["rheobase_pA"] is not None:
            ax[2].axvline(res["rheobase_pA"], color="k", ls=":", lw=0.8,
                          label=f"rheobase {res['rheobase_pA']:.0f} pA")
            ax[2].legend(fontsize=8)
        ax[2].set(xlabel="I (pA)", ylabel="rate (Hz)", title="f-I")
        fig.suptitle(f"cell calibration [{clamp.backend_name}]  {ts}", fontsize=10)
        fig.tight_layout()
        fig.savefig(stem + ".png", dpi=110)
        print(f"[save] {stem}.png")


if __name__ == "__main__":
    main()
