"""Train the DAQ-in-the-loop MNIST classifier, offline or on the rig.

Trains :class:`SNN_DAQ_Classifier` end to end. The cell is a
:class:`NiDAQClampLayer`; by default (``--grad-mode twin``) gradients
reach the encoder through a differentiable twin of the cell, while the
forward pass is the measured cell.

* ``--backend dummy`` (default): a spiking LIF in Python, no NI card.
* ``--backend real``: the live cell via ``libni.so``. Each sample is a
  real-time recording, so the real preset is small (~8 min), and
  ``--max-cell-min`` (30 by default) caps how long the cell is in the loop.

Run::

    cd snn-nidaq
    python train_classifier.py                                  # dummy
    python calibrate_cell.py --backend real                     # once per cell
    python train_classifier.py --backend real --cell runs/<ts>_cell.json \\
        --init-from runs/<dummy_ts>_best.pt                     # warm start

Saves on completion (or Ctrl-C)::

    runs/<ts>_classifier.pt   -- {"state_dict", "config"} from the last epoch
    runs/<ts>_best.pt         -- the same, from the best test_acc epoch
    runs/<ts>_metrics.csv     -- per-epoch loss / acc / wall time
    runs/<ts>_config.json     -- resolved arguments
    runs/<ts>_traces.npz      -- raw V, I, spikes of every trial (common.TraceRecorder)

Between cell trials (no cell time), by default:

* **head replay**: the readout head takes extra steps on the spike features
  of the last ``--replay-window`` epochs of training trials (replay.py);
* **twin refit**: once per epoch the twin's spike slope and tau_spk are
  refitted to those trials, tracking the cell as it runs down;
* a ``[cell]`` report of spikes per digit and of count vs current, which
  warns about silent classes and depolarization block (it never changes
  the rail).
"""
from __future__ import annotations

import argparse
import csv
import datetime
import json
import os
import sys
import time

import torch
import torch.nn as nn

import common
from cell_twin import fit_spike_model
from classifier_model import evaluate, make_mnist_subset
from replay import TrialBuffer, bin_counts, count_report, replay_head

# Per-epoch twin refit: the spike slope and the rate-path filter. Rheobase
# stays at the calibrated value; once training has settled the currents
# cluster at a few class levels and no longer pin it down (fits drifted to
# ~6 pA on the 2026-12-11 5-digit trials).
REFIT_KEYS = ("fI_slope_Hz_per_pA", "tau_spk_ms")


class _CellBudgetExceeded(Exception):
    """Raised inside the training loop when ``--max-cell-min`` is used up."""


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    common.add_rig_args(p)
    common.add_model_args(p)
    g = p.add_argument_group("training (None -> PRESETS[backend])")
    g.add_argument("--epochs", type=int, default=None)
    g.add_argument("--batch-size", type=int, default=None)
    g.add_argument("--n-per-class", type=int, default=None)
    g.add_argument("--n-per-class-test", type=int, default=None)
    g.add_argument("--lr", type=float, default=None)
    g.add_argument("--grad-clip", type=float, default=None,
                   help="Clip grad norm; 0 = off. Preset: 1.0 (dummy), off (real).")
    g.add_argument("--rail-penalty", type=float, default=None,
                   help="Weight of model.rail_loss(drive), which keeps the pre-tanh "
                        "drive out of the flat part of the +-max_abs_pA rail. "
                        "Default 1.0; 0 = off. On the dummy (350 pA rail) it took "
                        "5 digits from 78%% to 86%% and 10 digits from 59%% to 64%%.")
    g.add_argument("--i-penalty", type=float, default=None,
                   help="Weight of mean(((I - bias_pA) / 100 pA)^2) in the loss, to "
                        "pull the drive off the +-max_abs_pA rails. Default 0 (off). "
                        "0.01 barely changes the solution; >=0.02 cost ~30 points "
                        "of accuracy on the dummy.")
    g.add_argument("--max-cell-min", type=float, default=None,
                   help="Hard cap, in wall-clock minutes, on the time the cell is in "
                        "the loop (from DAQ start; includes test passes and the 0 pA "
                        "gaps while Python computes). Training stops before an epoch "
                        "that would pass it, or mid-epoch as a backstop; checkpoints "
                        "are still saved. Preset: 30 (real), 0 = off (dummy).")
    g.add_argument("--replay", action=argparse.BooleanOptionalAction, default=None,
                   help="Head replay between cell trials (default on).")
    g.add_argument("--replay-steps", type=int, default=None,
                   help="Head-only steps after each training batch (default 4).")
    g.add_argument("--replay-epoch-steps", type=int, default=None,
                   help="Head-only steps at the end of each epoch, before the test pass "
                        "(default 200).")
    g.add_argument("--replay-window", type=int, default=None,
                   help="Epochs of training trials kept for replay and the twin refit "
                        "(default 3).")
    g.add_argument("--replay-batch", type=int, default=None, help="Default 32.")
    g.add_argument("--head-lr", type=float, default=None,
                   help="Learning rate of the readout head (default 1e-3 with replay; "
                        "--lr without).")
    g.add_argument("--twin-refit", action=argparse.BooleanOptionalAction, default=None,
                   help="Refit the twin's spike slope and tau_spk to the buffered trials "
                        "once per epoch (default on; twin grad mode only).")
    g.add_argument("--save-traces", action=argparse.BooleanOptionalAction, default=True,
                   help="Save raw V / I / spikes of every trial to <ts>_traces.npz "
                        "(default on; ~9 KB per 100 ms trial).")
    g.add_argument("--seed", type=int, default=0,
                   help="Seed for torch + data subset. -1 = random each run.")
    g.add_argument("--init-from", type=str, default=None,
                   help="Warm-start from a checkpoint (model shape comes from it).")
    g.add_argument("--no-train", action="store_true",
                   help="Skip training; evaluate only (useful with --init-from).")
    g.add_argument("--out-dir", type=str, default="runs")
    return p.parse_args()


def epoch_housekeeping(args, model, clamp, buf, head_opt, gen, loss_fn, digits, refit):
    """End of a training epoch, before the test pass: replay, twin refit and
    the [cell] report. Runs at 0 pA. Returns extra metrics."""
    extra = {}
    if args.replay:
        r = replay_head(model.head, buf, head_opt, args.replay_epoch_steps,
                        args.replay_batch, gen, loss_fn)
        if r is not None:
            extra["replay_loss"] = r
            print(f"[replay] {args.replay_epoch_steps} head steps on {len(buf)} trials, "
                  f"loss {r:.3f}")
    if refit:
        I_np, C_np, _ = buf.arrays()
        new, info = fit_spike_model(I_np, C_np, args.enc_dt_ms, clamp.twin.params,
                                    fit=REFIT_KEYS, seed=args.seed)
        if new is not None:
            clamp.twin.set_params(**{k: new[k] for k in REFIT_KEYS})
            print(f"[twin] refit on {info['n_trials']} trials: slope "
                  f"{new['fI_slope_Hz_per_pA']:.3f} Hz/pA  tau_spk {new['tau_spk_ms']:.1f} ms  "
                  f"(NLL {info['nll_before']:.3f} -> {info['nll_after']:.3f}, "
                  f"count ratio {info['count_ratio']:.2f})")
        else:
            print(f"[twin] refit skipped: {info.get('skipped')}")
        p = clamp.twin.params
        extra.update(twin_slope=p["fI_slope_Hz_per_pA"], twin_tau_spk_ms=clamp.twin.tau_spk_ms)
    lines, cinfo = count_report(buf, digits)
    for line in lines:
        print(line)
    extra["fI_peak_obs_pA"] = cinfo["fI_peak_obs_pA"]
    return extra


def main():
    args = parse_args()
    explicit = common.explicit_op(args)
    head_lr_cli = args.head_lr
    init_state, init_cfg = (common.load_checkpoint(args.init_from)
                            if args.init_from else (None, {}))
    common.resolve(args, common.model_config(init_cfg), common.PRESETS[args.backend])
    if head_lr_cli is None and not args.replay:
        args.head_lr = args.lr               # replay off: exactly the old single optimizer
    cell = common.load_cell(args.cell)
    common.apply_cell(args, cell)
    op_src = common.resolve_operating_point(args, cell, init_cfg, explicit)

    if args.seed < 0:
        args.seed = torch.seed() % (2 ** 31)
    torch.manual_seed(args.seed)
    print(f"[seed] {args.seed}")

    ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    out_dir = common.out_dir(args.out_dir)

    train_loader, test_loader, digits = make_mnist_subset(
        digits=tuple(args.digits), n_per_class_train=args.n_per_class,
        n_per_class_test=args.n_per_class_test, batch_size=args.batch_size,
        seed=args.seed)
    n_train, n_test = len(train_loader.dataset), len(test_loader.dataset)
    print(f"[data] train={n_train}  test={n_test}  classes={digits}")

    epochs = 0 if args.no_train else args.epochs
    daq_secs = common.daq_seconds((epochs + 1) * (n_train + n_test),
                                  args.num_steps, args.settle_ms)
    print(f"[budget] cell time <= {daq_secs:.0f} s "
          f"({args.num_steps * common.DT_MS:.0f} ms stim + {args.settle_ms:.0f} ms settle "
          f"per sample)")
    cap_s = (args.max_cell_min or 0.0) * 60.0
    est_epoch_s = common.WALL_PER_CELL_S * common.daq_seconds(
        n_train + n_test, args.num_steps, args.settle_ms)
    if cap_s:
        est_total = epochs * est_epoch_s
        print(f"[budget] cap {args.max_cell_min:g} min with the cell in the loop; "
              f"plan ~{est_total / 60:.1f} min ({epochs} epochs x ~{est_epoch_s:.1f} s)")
        if est_total > cap_s:
            print(f"[budget] WARNING: only ~{int(cap_s // est_epoch_s)} of {epochs} epochs "
                  f"fit; training will stop at the cap.")
    print(f"[cell] {cell['source']}: R={cell['R_MOhm']:.0f} MOhm  tau={cell['tau_ms']:.1f} ms  "
          f"rheobase={cell['rheobase_pA']:.0f} pA  spike_thresh={args.spike_thresh_mV:.0f} mV"
          + ("  (dummy LIF shaped like this cell)"
             if args.backend == "dummy" and args.dummy_from_cell and common.cell_from_file(cell)
             else ""))
    print(common.format_drive(args, op_src))
    if "warning" in op_src:
        print(f"[drive] WARNING: {op_src['warning']}")

    clamp = common.build_clamp(args, cell, runtime_s=daq_secs * 1.5)
    t_start = time.time()                       # the cell is in the loop from here
    rec = common.TraceRecorder(t_start) if args.save_traces else None
    print(f"[daq] backend={clamp.backend_name}  grad_mode={clamp.grad_mode}")
    refit = bool(args.twin_refit) and clamp.grad_mode == "twin"
    if clamp.twin is not None:
        print(f"[twin] {clamp.twin.extra_repr()}" + ("  (refit each epoch)" if refit else ""))
    buf = TrialBuffer(max(1, args.replay_window) * n_train)
    gen = torch.Generator().manual_seed(args.seed)
    if args.replay:
        print(f"[replay] {args.replay_steps} head steps per batch + {args.replay_epoch_steps} "
              f"per epoch, batch {args.replay_batch}, window {args.replay_window} epochs "
              f"({buf.capacity} trials), head lr {args.head_lr:g}")

    config = {k: v for k, v in vars(args).items()}
    metrics: list[dict] = []
    best_acc = -1.0
    best_path = os.path.join(out_dir, f"{ts}_best.pt")
    model = None
    try:
        model = common.build_model(args, clamp)
        if init_state is not None:
            missing, unexpected = model.load_state_dict(init_state, strict=False)
            print(f"[init] {args.init_from}  missing={len(missing)} unexpected={len(unexpected)}")
            if missing or unexpected:
                print("[init] WARNING: checkpoint does not match this architecture; "
                      "unmatched weights stay at their initial values.")

        # Two optimizers so the head can learn faster than the encoder (and
        # take replay steps). With replay off and head_lr == lr this is the
        # same as one Adam over all parameters.
        head_params = list(model.head.parameters())
        head_ids = {id(p) for p in head_params}
        opt = torch.optim.Adam([p for p in model.parameters() if id(p) not in head_ids],
                               lr=args.lr)
        head_opt = torch.optim.Adam(head_params, lr=args.head_lr)
        loss_fn = nn.CrossEntropyLoss()

        if args.no_train:
            hook = rec.hook(0, "test") if rec is not None else None
            test_acc = evaluate(model, test_loader, record=hook)
            print(f"[eval-only] test_acc={test_acc:.3f}")
            metrics.append(dict(epoch=0, loss=float("nan"), train_acc=float("nan"),
                                test_acc=test_acc, wall_s=0.0,
                                elapsed_s=time.time() - t_start))

        last_epoch_s = est_epoch_s
        for epoch in range(epochs):
            t0 = time.time()
            if cap_s and (t0 - t_start) + last_epoch_s > cap_s:
                print(f"[budget] stopping before epoch {epoch+1}: "
                      f"{(t0 - t_start) / 60:.1f} min used, next epoch ~{last_epoch_s:.0f} s "
                      f"would pass the {args.max_cell_min:g} min cap")
                break
            running_loss = correct = seen = 0.0
            for x, y in train_loader:
                if cap_s and time.time() - t_start > cap_s:
                    raise _CellBudgetExceeded
                opt.zero_grad()
                logits, tr = model(x, return_trace=True)
                if rec is not None:
                    rec.add(epoch + 1, "train", x, y, logits, tr)
                ce = loss_fn(logits, y)
                loss = ce
                if args.rail_penalty:
                    loss = loss + args.rail_penalty * model.rail_loss(tr["drive"])
                if args.i_penalty:
                    dev = (tr["I"] - model.bias_pA) / 100.0
                    loss = loss + args.i_penalty * dev.pow(2).mean()
                head_opt.zero_grad()
                loss.backward()
                if args.grad_clip:                          # None or 0 = off
                    torch.nn.utils.clip_grad_norm_(model.parameters(), args.grad_clip)
                opt.step()
                head_opt.step()
                model.project_()
                running_loss += ce.item() * y.numel()   # report CE only
                correct += (logits.argmax(1) == y).sum().item()
                seen += y.numel()
                buf.add(tr["feats"], y, tr["I"][::model.ratio],
                        bin_counts(tr["spikes"], model.n_bins))
                if args.replay:
                    replay_head(model.head, buf, head_opt, args.replay_steps,
                                args.replay_batch, gen, loss_fn)
            # Train acc is accumulated over the epoch's own passes, so the
            # training set is not run through the cell a second time.
            train_acc = correct / seen
            extra = epoch_housekeeping(args, model, clamp, buf, head_opt, gen, loss_fn,
                                       digits, refit)
            hook = rec.hook(epoch + 1, "test") if rec is not None else None
            test_acc = evaluate(model, test_loader, record=hook)
            wall = time.time() - t0
            last_epoch_s = wall
            elapsed = time.time() - t_start
            avg_loss = running_loss / seen
            used = (f", {elapsed / 60:.1f}/{args.max_cell_min:g} min" if cap_s else "")
            print(f"epoch {epoch+1:2d}/{epochs}  loss={avg_loss:.4f}  "
                  f"train_acc={train_acc:.3f}  test_acc={test_acc:.3f}  "
                  f"({wall:.1f}s{used})")
            metrics.append(dict(epoch=epoch + 1, loss=avg_loss, train_acc=train_acc,
                                test_acc=test_acc, wall_s=wall, elapsed_s=elapsed, **extra))
            if test_acc > best_acc:
                best_acc = test_acc
                common.save_checkpoint(best_path, model, config)
                print(f"[best] epoch {epoch+1} test_acc={test_acc:.3f} -> {best_path}")
    except _CellBudgetExceeded:
        print(f"[budget] {args.max_cell_min:g} min cap hit mid-epoch; "
              f"saving partial checkpoint...", file=sys.stderr)
    except KeyboardInterrupt:
        print("\n[interrupt] saving partial checkpoint...", file=sys.stderr)
    finally:
        try:
            if model is not None:
                os.makedirs(out_dir, exist_ok=True)
                pt_path = os.path.join(out_dir, f"{ts}_classifier.pt")
                common.save_checkpoint(pt_path, model, config)
                with open(os.path.join(out_dir, f"{ts}_config.json"), "w") as f:
                    json.dump(config, f, indent=2)
                print(f"[save] {pt_path}")
                if metrics:
                    csv_path = os.path.join(out_dir, f"{ts}_metrics.csv")
                    keys = list(dict.fromkeys(k for m in metrics for k in m))
                    with open(csv_path, "w", newline="") as f:
                        w = csv.DictWriter(f, fieldnames=keys, restval="")
                        w.writeheader()
                        w.writerows(metrics)
                    print(f"[save] {csv_path}")
            if rec is not None and len(rec):
                try:
                    tr_path = rec.save(os.path.join(out_dir, f"{ts}_traces.npz"),
                                       dt_ms=common.DT_MS, digits=list(digits),
                                       config=json.dumps(config))
                    print(f"[save] {tr_path}  ({len(rec)} trials)")
                except Exception as e:   # never lose the checkpoint over this
                    print(f"[save] WARNING: traces not saved: {e!r}", file=sys.stderr)
        finally:
            clamp.close()

    print("done.")


if __name__ == "__main__":
    main()
