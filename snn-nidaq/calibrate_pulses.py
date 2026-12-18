"""Measure how the cell recovers between spikes, and fit the twin for --rearm.

Run it after calibrate_cell.py, on the same cell (about 50 s of cell time)::

    python calibrate_cell.py --backend real
    python calibrate_pulses.py --backend real --cell runs/<ts>_cell.json
    python compare_on_cell.py --backend real --cell runs/<ts>_cell.json \\
        --rearm runs/<ts>_rearm.json --unit-window-ms 15 ...

Trials of 200 ms after 100 ms at 0 pA, shuffled: steady current, 20 ms pulses
with 10 ms gaps at 0 pA, and pulses that each have a random current. Currents
run from the cell's rheobase to its rail (``rail_pA``) and are never negative.
A third of the random trials is held out to test the fit. Writes
``runs/<ts>_rearm.json`` and ``runs/<ts>_rearm_traces.npz``.
"""
from __future__ import annotations

import argparse
import datetime
import json
import os

import numpy as np
import torch

import common
from cell_twin import CellTwin, bin_sum, fit_rearm, fit_spike_model, rearm_spikes, soft_rate, _lowpass
from ni_torch_layer import detect_spikes

T_MS, ON, OFF, BIN = 200, 20, 10, 10
STEADY, PULSED, RANDOM = 0, 1, 2


def protocol(lo: float, hi: float, reps: int, n_random: int, seed: int = 0):
    """``(I (T_MS, N) pA, kind (N,), level (N,))`` in shuffled order."""
    rng = np.random.default_rng(seed)
    t = np.arange(T_MS)
    on, cyc = t % (ON + OFF) < ON, t // (ON + OFF)
    levels = np.linspace(lo, hi, 6)
    rows = [(np.where(on | (k == STEADY), i, 0.0), k, i)
            for _ in range(reps) for i in levels for k in (STEADY, PULSED)]
    rows += [(np.where(on, rng.choice(np.r_[0.0, levels], cyc.max() + 1)[cyc], 0.0), RANDOM, 0.0)
             for _ in range(n_random)]
    rows = [rows[i] for i in rng.permutation(len(rows))]
    return (np.stack([r[0] for r in rows], 1), np.array([r[1] for r in rows]),
            np.array([r[2] for r in rows]))


def fit(I, C, kind, level, cell):
    """Fit, and print how both twins do on the held-out random trials."""
    held = np.zeros(len(kind), bool)
    held[np.flatnonzero(kind == RANDOM)[::3]] = True
    p = fit_rearm(I[:, ~held], C[~held], cell["rheobase_pA"])
    plain, _ = fit_spike_model(I[:, ~held], C[~held], 1.0, CellTwin.from_cell(1.0, cell).params)
    X = torch.tensor(I, dtype=torch.float64)
    pred = {"re-arming twin": bin_sum(rearm_spikes(X, p), BIN).numpy()}
    if plain:
        x = _lowpass(X, torch.tensor(plain["tau_spk_ms"] or plain["tau_ms"], dtype=X.dtype), 1.0)
        pred["plain twin"] = bin_sum(1e-3 * soft_rate(
            x, plain["rheobase_pA"], plain["fI_slope_Hz_per_pA"], plain["soft_pA"]), BIN).numpy()
    test = {}
    for name, q in pred.items():
        q = q[held] + 1e-6
        test[name] = dict(nll=float((q - C[held] * np.log(q)).mean()),
                          r_10ms=float(np.corrcoef(q.ravel(), C[held].ravel())[0, 1]))
        print(f"[fit] {name:15s} held-out trials ({held.sum()}): r per 10 ms "
              f"{test[name]['r_10ms']:.2f}, NLL {test[name]['nll']:.3f}")
    print("[fit] spikes in 200 ms, measured (re-arming twin)\n        pA    steady        pulsed")
    n, m = C.sum(1), pred["re-arming twin"].sum(1)
    for i in np.unique(level[kind != RANDOM]):
        a, b = ((kind == k) & (level == i) for k in (STEADY, PULSED))
        print(f"  {i:8.0f}  {n[a].mean():4.1f} ({m[a].mean():.1f})    {n[b].mean():4.1f} ({m[b].mean():.1f})")
    return p, test


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    common.add_rig_args(ap)
    ap.add_argument("--reps", type=int, default=5, help="Repeats of each steady / pulsed level.")
    ap.add_argument("--n-random", type=int, default=90)
    ap.add_argument("--max-pA", type=float, default=None, help="Default: the cell's rail_pA.")
    ap.add_argument("--out-dir", type=str, default="runs")
    args = ap.parse_args(argv)
    if not args.cell:
        raise SystemExit("needs --cell: run calibrate_cell.py on this cell first")
    common.resolve(args, dict(settle_ms=100.0, dummy_from_cell=True, grad_mode="detach"))
    cell = common.load_cell(args.cell)
    common.apply_cell(args, cell)
    hi = args.max_pA or cell.get("rail_pA")
    if not hi:
        raise SystemExit(f"{args.cell} has no rail_pA: pass --max-pA")
    I, kind, level = protocol(float(cell["rheobase_pA"]), float(hi), args.reps, args.n_random)
    ratio, N = int(round(1 / common.DT_MS)), I.shape[1]
    secs = N * (T_MS + args.settle_ms) / 1000
    print(f"[protocol] {N} trials, {secs:.0f} s on the cell, {I.min():.0f} to {I.max():.0f} pA")
    clamp = common.build_clamp(args, cell, runtime_s=2 * secs)
    V, base = [], []
    try:
        print(f"[daq] backend={clamp.backend_name}", flush=True)
        for i in range(0, N, 25):
            with torch.no_grad():
                out = clamp(torch.from_numpy(np.repeat(I[:, i:i + 25], ratio, axis=0)))
            V.append(out.V.numpy().T * 1e3)
            base.append(out.baseline.numpy() * 1e3)
            print(f"  {min(i + 25, N):4d}/{N}  rest {np.median(base[-1]):.1f} mV", flush=True)
    except KeyboardInterrupt:
        print("[interrupt] fitting what there is")
    finally:
        clamp.close()
        print("[daq] closed", flush=True)
    V, base = np.concatenate(V), np.concatenate(base)
    n = len(V)
    I, kind, level = I[:, :n], kind[:n], level[:n]
    spikes = np.stack([detect_spikes(v, args.spike_thresh_mV, 2 * ratio) for v in V])
    C = spikes.reshape(n, T_MS // BIN, BIN * ratio).sum(2).astype(float)

    ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    stem = os.path.join(common.out_dir(args.out_dir), f"{ts}_rearm")
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    np.savez_compressed(stem + "_traces.npz", V_mV=V.astype(np.float32), baseline_mV=base,
                        spikes=spikes.astype(np.uint8), I_pA_per_ms=I.T.astype(np.float32),
                        kind=kind, level_pA=level, dt_ms=common.DT_MS)
    print(f"[save] {stem}_traces.npz")
    p, test = fit(I, C, kind, level, cell)
    # The run uses a softer threshold than the fit: silent trials keep a gradient.
    with open(stem + ".json", "w") as f:
        json.dump(dict(p, soft_pA=20.0, source=f"{args.cell}, {stem}_traces.npz", held_out=test),
                  f, indent=2)
    print(f"[save] {stem}.json   (use with --rearm)")


if __name__ == "__main__":
    main()
