"""Diagnostic plot: bottleneck current ``I(t)`` and the cell's raw ``V(t)``.

Runs one test image per class through the encoder and the cell and plots:

  row 1 : input image (title: true digit and prediction)
  row 2 : bottleneck current I(t) in pA, with the cell's rheobase dashed
  row 3 : raw membrane V(t) in mV, the pre-trial baseline (dotted) and
          detected spike onsets (red ticks)

Example::

    cd snn-nidaq
    python debug_plot.py                                   # untrained, dummy
    python debug_plot.py --init-from runs/<ts>_best.pt     # shape from the checkpoint
    python debug_plot.py --backend real --cell runs/<ts>_cell.json --init-from ...
"""
from __future__ import annotations

import argparse

import torch

import common
from classifier_model import make_mnist_subset


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    common.add_rig_args(p)
    common.add_model_args(p)
    p.add_argument("--init-from", type=str, default=None,
                   help="Checkpoint to load; the model shape comes from its config.")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", type=str, default=None,
                   help="Save the figure here instead of showing it.")
    return p.parse_args()


def main():
    args = parse_args()
    explicit = common.explicit_op(args)
    state, cfg = (common.load_checkpoint(args.init_from) if args.init_from else (None, {}))
    rig = {k: v for k, v in common.PRESETS[args.backend].items()
           if k in ("cell", "dummy_from_cell")}
    common.resolve(args, common.model_config(cfg), rig)
    cell = common.load_cell(args.cell)
    common.apply_cell(args, cell)
    src = common.resolve_operating_point(args, cell, cfg, explicit)
    print(common.format_drive(args, src))
    if "warning" in src:
        print(f"[drive] WARNING: {src['warning']}")
    torch.manual_seed(args.seed)

    import matplotlib
    if args.out is not None:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    _, test_loader, digits = make_mnist_subset(
        digits=tuple(args.digits), n_per_class_train=1, n_per_class_test=8,
        batch_size=1, seed=args.seed)
    seen = {}
    for x, y in test_loader:
        seen.setdefault(int(y.item()), x[0])
        if len(seen) == len(digits):
            break
    labels = sorted(seen)
    xs = torch.stack([seen[c] for c in labels])                    # (C, 784)

    runtime = common.daq_seconds(len(labels), args.num_steps, args.settle_ms) * 1.5
    clamp = common.build_clamp(args, cell, runtime_s=runtime, grad_mode="detach")
    print(f"[daq] backend={clamp.backend_name}  spike_thresh={args.spike_thresh_mV} mV  "
          f"settle={args.settle_ms} ms")
    try:
        model = common.build_model(args, clamp)
        if state is not None:
            missing, unexpected = model.load_state_dict(state, strict=False)
            print(f"[init] {args.init_from}  missing={len(missing)}  unexpected={len(unexpected)}")
        with torch.no_grad():
            logits, tr = model(xs, return_trace=True)
        pred = logits.argmax(1)
    finally:
        clamp.close()

    I, V, S, base = tr["I"], tr["V"] * 1e3, tr["spikes"], tr["baseline"] * 1e3
    T, C = I.shape
    t_ms = (torch.arange(T) * common.DT_MS).numpy()

    fig, axes = plt.subplots(3, C, figsize=(3.4 * C, 7.0), squeeze=False)
    for c in range(C):
        ax = axes[0, c]
        ax.imshow(xs[c].view(28, 28).numpy(), cmap="gray")
        ax.set_xticks([]); ax.set_yticks([])
        ok = "" if int(pred[c]) == labels[c] else "  (wrong)"
        ax.set_title(f"digit={digits[labels[c]]}  pred={digits[int(pred[c])]}{ok}")

        ax = axes[1, c]
        ax.plot(t_ms, I[:, c].numpy(), lw=0.6)
        ax.axhline(cell["rheobase_pA"], color="k", lw=0.6, ls="--", alpha=0.5)
        ax.axhline(0, color="k", lw=0.4, alpha=0.3)
        ax.set_ylabel("I (pA)" if c == 0 else "")
        ax.set_xlim(0, t_ms[-1])

        ax = axes[2, c]
        ax.plot(t_ms, V[:, c].numpy(), lw=0.6, color="C1")
        ax.axhline(base[c].item(), color="k", lw=0.6, ls=":", alpha=0.6)
        onsets = S[:, c].nonzero().flatten().numpy()
        if onsets.size:
            top = V[:, c].max().item()
            ax.plot(t_ms[onsets], [top + 3] * onsets.size, "|", color="r", ms=8)
        ax.text(0.98, 0.05, f"spikes={onsets.size}", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=8, color="r")
        ax.set_xlabel("t (ms)")
        ax.set_ylabel("V (mV)" if c == 0 else "")
        ax.set_xlim(0, t_ms[-1])

    fig.suptitle(f"Bottleneck I and cell V  [{clamp.backend_name}, {T} steps x "
                 f"{common.DT_MS} ms, cell: {cell['source']}]", fontsize=10)
    fig.tight_layout()
    if args.out:
        fig.savefig(args.out, dpi=120)
        print(f"[save] {args.out}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
