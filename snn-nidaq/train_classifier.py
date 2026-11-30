"""Train the DAQ-in-the-loop MNIST classifier, offline or on the rig.

Trains :class:`SNN_DAQ_Classifier` end-to-end (encoder + 1-channel
bottleneck + post-DAQ head) on a small MNIST digit subset. The cell is a
:class:`NiDAQClampLayer` with ``grad_mode="surrogate"``, so gradients
pass straight through the DAQ to the encoder.

Two backends share this one script:

* ``--backend dummy`` (default) — pure-numpy passive LIF, no NI card.
* ``--backend real``  — the live cell via ``libni.so`` (rig host, NI card,
  real-time kernel). Each sample is a real-time recording, so the real
  preset is aggressively small.

Each backend has its own preset defaults (see ``PRESETS``); any CLI flag
overrides its preset value.

Run::

    cd snn-nidaq
    python train_classifier.py                                # dummy
    python train_classifier.py --backend real --epochs 1      # rig
    # warm-start the rig from an offline run to save cell time:
    python train_classifier.py --backend real \\
        --init-from runs/<dummy_ts>_classifier.pt

Wall-clock budget on the rig (rough): ``epochs * train_size * num_steps
* dt_ms`` of real-time DAQ I/O, plus per-batch Python overhead.

Saves on completion (or Ctrl-C)::

    runs/<timestamp>_classifier.pt    -- model state_dict
    runs/<timestamp>_metrics.csv      -- per-epoch loss / acc
    runs/<timestamp>_config.json      -- resolved CLI args (read by debug_plot.py)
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

from ni_torch_layer import NiDAQClampLayer
from classifier_model import SNN_DAQ_Classifier, evaluate, make_mnist_subset


# Per-backend defaults. The dummy's passive cell needs a lower proxy-spike
# threshold to actually cross; the real rig uses the standard -30 mV.
PRESETS = {
    "dummy": dict(epochs=15, num_steps=5000, n_per_class=200,
                  n_per_class_test=50, batch_size=16, lr=5e-4,
                  init_scale_pA=150.0, vthresh_mV=-55.0, grad_clip=1.0),
    "real": dict(epochs=30, num_steps=1000, n_per_class=20,
                 n_per_class_test=10, batch_size=1, lr=3e-4,
                 init_scale_pA=100.0, vthresh_mV=-30.0, grad_clip=None),
}


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--backend", choices=tuple(PRESETS), default="dummy")
    # None -> filled from PRESETS[backend].
    p.add_argument("--epochs", type=int, default=None)
    p.add_argument("--batch-size", type=int, default=None,
                   help="Mini-batch size (serialised through the cell).")
    p.add_argument("--num-steps", type=int, default=None,
                   help="Time steps per sample (dt=0.1 ms). 5000 = 500 ms.")
    p.add_argument("--n-per-class", type=int, default=None)
    p.add_argument("--n-per-class-test", type=int, default=None)
    p.add_argument("--lr", type=float, default=None)
    p.add_argument("--init-scale-pA", type=float, default=None)
    p.add_argument("--vthresh-mV", type=float, default=None,
                   help="Proxy-spike threshold. Presets: -55 (dummy), -30 (real).")
    p.add_argument("--grad-clip", type=float, default=None,
                   help="Clip grad norm. Preset: 1.0 (dummy), off (real).")
    p.add_argument("--vreset-mV", type=float, default=-70.0)
    p.add_argument("--num-hidden", type=int, default=64)
    p.add_argument("--digits", type=int, nargs="+", default=[0, 1, 7])
    p.add_argument("--seed", type=int, default=0,
                   help="Seed for torch + data subset. -1 = random each run.")
    p.add_argument("--init-from", type=str, default=None,
                   help="Load a state_dict (e.g. runs/<ts>_classifier.pt).")
    p.add_argument("--no-train", action="store_true",
                   help="Skip training; evaluate only (useful with --init-from).")
    p.add_argument("--out-dir", type=str, default="runs")
    p.add_argument("--ai-chan", type=str, default="Dev1/ai0")
    p.add_argument("--ao-chan", type=str, default="Dev1/ao0")
    args = p.parse_args()
    for k, v in PRESETS[args.backend].items():
        if getattr(args, k) is None:
            setattr(args, k, v)
    return args


def save_checkpoint(out_dir: str, ts: str, model: nn.Module,
                    metrics: list[dict], config: dict) -> list[str]:
    os.makedirs(out_dir, exist_ok=True)
    pt_path = os.path.join(out_dir, f"{ts}_classifier.pt")
    csv_path = os.path.join(out_dir, f"{ts}_metrics.csv")
    cfg_path = os.path.join(out_dir, f"{ts}_config.json")
    torch.save(model.state_dict(), pt_path)
    with open(cfg_path, "w") as f:
        json.dump(config, f, indent=2)
    paths = [pt_path, cfg_path]
    if metrics:
        with open(csv_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(metrics[0].keys()))
            writer.writeheader()
            writer.writerows(metrics)
        paths.append(csv_path)
    return paths


def main():
    args = parse_args()
    if args.seed < 0:
        args.seed = torch.seed()
    else:
        torch.manual_seed(args.seed)
    print(f"[seed] {args.seed}")

    ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    here = os.path.dirname(os.path.abspath(__file__))
    out_dir = args.out_dir if os.path.isabs(args.out_dir) \
        else os.path.join(here, args.out_dir)

    # ---- data ----
    train_loader, test_loader, digits = make_mnist_subset(
        digits=tuple(args.digits),
        n_per_class_train=args.n_per_class,
        n_per_class_test=args.n_per_class_test,
        batch_size=args.batch_size,
        seed=args.seed,
    )
    print(f"[data] train={len(train_loader.dataset)}  "
          f"test={len(test_loader.dataset)}  classes={digits}")

    # Wall-clock budget estimate (DAQ time only, ignoring Python overhead).
    daq_secs = (args.epochs
                * len(train_loader.dataset)
                * args.num_steps * 0.0001)
    runtime_budget = max(daq_secs * 1.5, 2.0)
    print(f"[budget] estimated DAQ time: {daq_secs:.1f} s "
          f"(runtime arg: {runtime_budget:.1f} s)")

    # ---- DAQ ----
    clamp = NiDAQClampLayer(
        dt_ms=0.1,
        proxy_spike=True,
        vthresh_mV=args.vthresh_mV,
        vreset_mV=args.vreset_mV,
        grad_mode="surrogate",
        use_dummy=args.backend == "dummy",
        runtime=runtime_budget,
        ai_chan=args.ai_chan,
        ao_chan=args.ao_chan,
    )
    print(f"[daq] backend={clamp.backend_name}")

    metrics: list[dict] = []
    try:
        # ---- model ----
        model = SNN_DAQ_Classifier(
            daq=clamp,
            num_classes=len(digits),
            num_steps=args.num_steps,
            num_hidden=args.num_hidden,
            init_scale_pA=args.init_scale_pA,
        )
        if args.init_from:
            sd = torch.load(args.init_from, map_location="cpu")
            missing, unexpected = model.load_state_dict(sd, strict=False)
            print(f"[init] loaded {args.init_from}  "
                  f"missing={len(missing)} unexpected={len(unexpected)}")

        opt = torch.optim.Adam(model.parameters(), lr=args.lr)
        loss_fn = nn.CrossEntropyLoss()

        if args.no_train:
            test_acc = evaluate(model, test_loader)
            print(f"[eval-only] test_acc={test_acc:.3f}")
            metrics.append(dict(epoch=0, loss=float("nan"),
                                train_acc=float("nan"), test_acc=test_acc,
                                wall_s=0.0))
        else:
            for epoch in range(args.epochs):
                t0 = time.time()
                running_loss = 0.0
                n_batches = 0
                for x, y in train_loader:
                    opt.zero_grad()
                    logits = model(x)
                    loss = loss_fn(logits, y)
                    loss.backward()
                    if args.grad_clip is not None:
                        torch.nn.utils.clip_grad_norm_(model.parameters(), args.grad_clip)
                    opt.step()
                    running_loss += loss.item()
                    n_batches += 1
                train_acc = evaluate(model, train_loader)
                test_acc = evaluate(model, test_loader)
                wall = time.time() - t0
                avg_loss = running_loss / max(n_batches, 1)
                print(
                    f"epoch {epoch+1:2d}/{args.epochs}  "
                    f"loss={avg_loss:.4f}  "
                    f"train_acc={train_acc:.3f}  test_acc={test_acc:.3f}  "
                    f"({wall:.1f}s)"
                )
                metrics.append(dict(epoch=epoch + 1, loss=avg_loss,
                                    train_acc=train_acc, test_acc=test_acc,
                                    wall_s=wall))
    except KeyboardInterrupt:
        print("\n[interrupt] saving partial checkpoint...", file=sys.stderr)
    finally:
        # Always release the DAQ task handles, even on Ctrl-C / exception.
        try:
            for path in save_checkpoint(out_dir, ts, model, metrics, vars(args)):
                print(f"[save] {path}")
        except NameError:
            pass    # model never got built
        clamp.close()

    print("done.")


if __name__ == "__main__":
    main()
