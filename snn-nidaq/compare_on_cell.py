"""Does learning go through the living neuron, and does the neuron matter?

Trains fully spiking networks (:mod:`spiking_model`) **from scratch** and
compares three of them on the same cell:

``neuron``   trained through the neuron: the forward pass is the cell, and
             gradients reach the encoder through the cell's twin.
``decoder``  the same starting network, images and input spikes, but only
             the decoder learns. What ``neuron`` gains over it can only have
             come from the encoder learning through the cell.
``model``    the same starting network, trained beforehand on a stand-in
             (an LIF shaped like the calibration) and only *tested* on the
             cell. What ``neuron`` gains over it is what the living neuron
             adds beyond a simple model of it.

Run::

    cd snn-nidaq
    python compare_on_cell.py                                     # rehearsal, dummy
    python calibrate_cell.py --backend real                       # once per cell
    python compare_on_cell.py --backend real --cell runs/<ts>_cell.json

On the cell, in order (about 12 min with the defaults):

1. Training. Batches for ``neuron`` and ``decoder`` alternate, and their
   order flips every batch, so rundown affects both equally.
2. Final test: new images, all networks interleaved. The networks are
   used as they are at the end of training (no best-epoch selection).
3. Repeats: the same currents several times, which measures how often the
   cell agrees with itself.

``model`` trains before the DAQ starts (about 1 min), so the cell is not in
the loop during that time. Ctrl-C during training goes straight to the final test;
Ctrl-C again saves and stops. ``--max-cell-min`` (30 on the rig) ends
training early enough to leave time for steps 2 and 3.

Saves ``runs/<ts>_compare_{config.json,nets.pt,metrics.csv,traces.npz,
summary.json,summary.png}``. ``--summarise runs/<ts>_compare_traces.npz`` redoes
the summary from the saved files.
"""
from __future__ import annotations

import argparse
import copy
import csv
import datetime
import json
import os
import time

import numpy as np
import torch
import torch.nn as nn

import common
from cell_twin import RearmingTwin, fit_spike_model
from classifier_model import make_mnist_subset
from replay import TrialBuffer, bin_counts, count_report, replay_head
from spiking_model import SpikingClassifier

ARMS = ("neuron", "decoder", "model")
PHASES = ("train", "monitor", "final", "repeat")
REFIT_KEYS = ("fI_slope_Hz_per_pA", "tau_spk_ms")
NET_KEYS = ("num_hidden", "num_steps", "max_abs_pA", "neg_abs_pA", "rate_hz", "psc_pA",
            "psc_max_pA", "rate_max_hz", "unit_window_ms", "pulses", "rhythm_ms")
RIG_KEYS = ("cell", "dummy_from_cell", "max_cell_min", "settle_ms", "scalefactor_in",
            "scalefactor_out", "ai_chan", "ao_chan", "neg_mV")


# ---------------------------------------------------------------------------
# Options
# ---------------------------------------------------------------------------

def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    common.add_rig_args(p)
    g = p.add_argument_group("experiment")
    g.add_argument("--arms", nargs="+", choices=ARMS, default=list(ARMS))
    g.add_argument("--digits", type=int, nargs="+", default=[0, 1, 7])
    g.add_argument("--trials", type=int, default=1500,
                   help="Training trials per network, each a new image.")
    g.add_argument("--batch-size", type=int, default=4)
    g.add_argument("--n-final", type=int, default=50, help="Final test images per digit.")
    g.add_argument("--n-monitor", type=int, default=10,
                   help="Other test images per digit, used for the learning curve.")
    g.add_argument("--monitor-every", type=int, default=300, help="Training trials between "
                   "monitor tests.")
    g.add_argument("--n-repeat", type=int, default=10,
                   help="Currents per digit that are repeated at the end (0 = skip).")
    g.add_argument("--repeats", type=int, default=5)
    g.add_argument("--max-cell-min", type=float, default=None,
                   help="Cap on the time the cell is in the loop. Default 30 (real), "
                        "none (dummy).")
    g.add_argument("--dummy-cell", type=str, default=None,
                   help="Dummy backend: shape the 'living' cell from this calibration "
                        "instead of --cell, so that the stand-in is imperfect.")
    g.add_argument("--seed", type=int, default=0)
    g.add_argument("--out-dir", type=str, default="runs")
    g.add_argument("--summarise", type=str, default=None, metavar="TRACES_NPZ",
                   help="Only redo the summary of a finished run.")
    g = p.add_argument_group("network and learning")
    g.add_argument("--num-hidden", type=int, default=64)
    g.add_argument("--num-steps", type=int, default=1000, help="0.1 ms steps per trial.")
    g.add_argument("--pulses", type=int, default=0,
                   help="Split the trial into this many current pulses (--rhythm-ms), each "
                        "with its own --num-hidden units. Sets --num-steps. 0 = off.")
    g.add_argument("--rhythm-ms", type=int, nargs=2, default=[20, 10], metavar=("ON", "OFF"),
                   help="Pulse length, and the gap at 0 pA before each pulse.")
    g.add_argument("--unit-window-ms", type=int, default=0,
                   help="Each hidden unit responds only in its own window of this length; "
                        "the latencies tile the trial. 0 = units respond throughout.")
    g.add_argument("--rearm", type=str, default=None, metavar="JSON",
                   help="Train through a twin that has to be released before it can spike "
                        "again, e.g. cells/rearm_20261217.json. It is not refitted.")
    g.add_argument("--unit-hz", type=float, default=None,
                   help="Rate of the starting units (default 30; 60 with --unit-window-ms).")
    g.add_argument("--rate-hz", type=float, default=100.0, help="Rate of a white pixel.")
    g.add_argument("--psc-pA", type=float, default=10.0,
                   help="Peak postsynaptic current for a weight of 1.")
    g.add_argument("--psc-max-pA", type=float, default=60.0,
                   help="Largest postsynaptic current any unit may have.")
    g.add_argument("--rate-max-hz", type=float, default=None,
                   help="Units firing faster than this are penalised (default 60; 120 with "
                        "--unit-window-ms).")
    g.add_argument("--start-pA", type=float, default=None,
                   help="Mean current of the starting network (default 1.8 x rheobase).")
    g.add_argument("--max-abs-pA", type=float, default=None,
                   help="Positive rail. Default: the calibration's f-I peak.")
    g.add_argument("--neg-abs-pA", type=float, default=None,
                   help="Negative rail. Default: --neg-mV / R.")
    g.add_argument("--neg-mV", type=float, default=None)
    g.add_argument("--lr", type=float, default=1e-3, help="Encoder.")
    g.add_argument("--head-lr", type=float, default=3e-3, help="Decoder.")
    g.add_argument("--rate-penalty", type=float, default=0.1)
    g.add_argument("--rail-penalty", type=float, default=1.0)
    g.add_argument("--replay-steps", type=int, default=4,
                   help="Decoder steps on recent trials after each batch.")
    g.add_argument("--buffer", type=int, default=600, help="Trials kept for replay and "
                   "the twin refit.")
    g.add_argument("--refit-every", type=int, default=60, help="Trials between twin refits.")
    return p.parse_args(argv)


def resolve(args):
    """Fill the rig defaults and set the rails from the calibration."""
    if args.backend == "real" and not args.cell:
        raise SystemExit("--backend real needs --cell: run calibrate_cell.py on this cell first")
    explicit = common.explicit_op(args)
    for k, v in (("unit_hz", 30.0), ("rate_max_hz", 60.0)):
        if getattr(args, k) is None:
            setattr(args, k, 2 * v if args.unit_window_ms else v)
    if args.pulses:
        args.num_steps = int(round(args.pulses * sum(args.rhythm_ms) / common.DT_MS))
        args.num_hidden *= args.pulses
    for src in (common.PRESETS[args.backend], common.DEFAULTS):
        for k in RIG_KEYS:
            if getattr(args, k, None) is None and src.get(k) is not None:
                setattr(args, k, src[k])
    args.readout, args.grad_mode = "spikes", "twin"
    args.bias_pA = 0.0                                      # no holding current
    if args.max_abs_pA is None and not common.load_cell(args.cell).get("rail_pA"):
        raise SystemExit(f"{args.cell} has no rail_pA: re-run calibrate_cell.py, or pass "
                         f"--max-abs-pA")
    cell = common.load_cell(args.cell)
    common.apply_cell(args, cell)
    src = common.resolve_operating_point(args, cell, {}, explicit)
    if args.start_pA is None:
        args.start_pA = min(1.8 * float(cell["rheobase_pA"]), 0.6 * args.max_abs_pA)
    return cell, src


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------

def load_images(args, n_tune: int = 60):
    """Training images (each used once), tuning images, monitor and final test sets."""
    C = len(args.digits)
    n_train = -(-(args.trials + n_tune) // C)
    tr, te, _ = make_mnist_subset(tuple(args.digits), n_train,
                                  args.n_monitor + args.n_final, seed=args.seed)

    def stack(ds):
        xy = [ds[i] for i in range(len(ds))]
        return torch.stack([x for x, _ in xy]), torch.tensor([y for _, y in xy])

    X, Y = stack(tr.dataset)
    Xt, Yt = stack(te.dataset)
    mon = torch.cat([torch.nonzero(Yt == c)[:args.n_monitor, 0] for c in range(C)])
    fin = torch.cat([torch.nonzero(Yt == c)[args.n_monitor:, 0] for c in range(C)])
    # Mix the digits, so that a batch or an interrupted test is not one digit.
    g = torch.Generator().manual_seed(args.seed)
    mon, fin = mon[torch.randperm(len(mon), generator=g)], fin[torch.randperm(len(fin), generator=g)]
    return dict(tune=X[:n_tune], train=(X[n_tune:], Y[n_tune:]),
                monitor=(Xt[mon], Yt[mon]), final=(Xt[fin], Yt[fin]))


# ---------------------------------------------------------------------------
# Networks
# ---------------------------------------------------------------------------

def build_net(cfg: dict, daq) -> SpikingClassifier:
    return SpikingClassifier(daq, num_classes=len(cfg["digits"]),
                             **{k: cfg[k] for k in NET_KEYS if k in cfg})


class Arm:
    """One network with its optimizers and its buffer of recent trials."""

    def __init__(self, name: str, net: SpikingClassifier, args):
        self.name, self.net, self.args = name, net, args
        self.learn_encoder = name != "decoder"
        self.head = list(net.head.parameters())
        self.enc = [net.w, *net.fc1.parameters()]
        self.opt = torch.optim.Adam(self.enc, lr=args.lr)
        self.head_opt = torch.optim.Adam(self.head, lr=args.head_lr)
        self.buf = TrialBuffer(args.buffer)
        self.gen = torch.Generator().manual_seed(args.seed)
        self.loss_fn = nn.CrossEntropyLoss()

    def train_batch(self, x, y, step: int):
        """One batch through whatever ``net.daq`` is. Returns (logits, trace)."""
        a, net = self.args, self.net
        torch.manual_seed(a.seed * 100003 + step)           # same input spikes in every arm
        self.opt.zero_grad(set_to_none=True)
        self.head_opt.zero_grad(set_to_none=True)
        if self.learn_encoder:
            logits, tr = net(x, return_trace=True)
        else:
            with torch.no_grad():
                _, tr = net(x, return_trace=True)
            logits = net.head(tr["feats"])
        loss = self.loss_fn(logits, y)
        if self.learn_encoder:
            loss = (loss + a.rail_penalty * net.rail_loss(tr["drive"])
                    + a.rate_penalty * net.rate_loss(tr["unit_spikes"]))
        loss.backward()
        nn.utils.clip_grad_norm_(self.head, 1.0)
        self.head_opt.step()
        if self.learn_encoder:
            nn.utils.clip_grad_norm_(self.enc, 1.0)
            self.opt.step()
            net.project_()
        self.buf.add(tr["feats"], y, tr["I"][::net.ratio], bin_counts(tr["spikes"], net.n_bins))
        replay_head(net.head, self.buf, self.head_opt, a.replay_steps, 32, self.gen, self.loss_fn)
        return logits, tr

    def refit(self):
        """Fit the twin's spike slope and filter to this arm's recent trials."""
        I, C, _ = self.buf.arrays()
        twin = self.net.daq.twin
        if isinstance(twin, RearmingTwin):
            return
        # A short pulse needs more current than the long calibration steps did.
        keys = REFIT_KEYS + ("rheobase_pA",) * bool(self.net.pulses)
        new, _ = fit_spike_model(I, C, SpikingClassifier.ENC_DT_MS, twin.params,
                                 fit=keys, steps=100, max_trials=300)
        if new is not None:
            twin.set_params(**{k: new[k] for k in keys})


@torch.no_grad()
def test_interleaved(arms, data, phase: str, seed: int, seen: int, rec=None, batch: int = 10):
    """All arms on the same images and input spikes, a batch at a time, with
    the order of the arms rotating. Returns ``{name: accuracy}``."""
    X, Y = data
    ok = {a.name: 0 for a in arms}
    n = 0
    for b, i in enumerate(range(0, len(Y), batch)):
        x, y = X[i:i + batch], Y[i:i + batch]
        k = b % len(arms)
        for a in arms[k:] + arms[:k]:
            torch.manual_seed(1_000_003 * (1 + PHASES.index(phase)) + seed * 1009 + b)
            logits, tr = a.net(x, return_trace=True)
            ok[a.name] += int((logits.argmax(1) == y).sum())
            if rec is not None:
                rec.add_trial(a.name, phase, seen, x, y, logits, tr, item=np.arange(i, i + len(y)))
        n += len(y)
    return {k: v / n for k, v in ok.items()}


class Recorder(common.TraceRecorder):
    """TraceRecorder plus, per trial: ``arm`` and ``phase`` (indices into
    ARMS, PHASES), ``item`` (image index within the phase; -1 in training) and
    ``unit_spikes`` (bits, ``np.unpackbits(..., axis=-1)`` -> (T_enc, H))."""

    def add_trial(self, arm, phase, seen, x, y, logits, tr, item=None):
        self.add(seen, "train" if phase == "train" else "test", x, y, logits, tr)
        B = int(y.numel())
        self.rows["arm"].append(np.full(B, ARMS.index(arm), np.uint8))
        self.rows["phase"].append(np.full(B, PHASES.index(phase), np.uint8))
        self.rows["item"].append(np.full(B, -1, np.int16) if item is None
                                 else np.asarray(item, np.int16))
        S = tr["unit_spikes"].detach().permute(1, 0, 2).cpu().numpy().astype(bool)
        self.rows["unit_spikes"].append(np.packbits(S, axis=-1))


# ---------------------------------------------------------------------------
# Experiment
# ---------------------------------------------------------------------------

def stand_in_clamp(args, cell):
    """The dummy LIF shaped like the calibration."""
    a = copy.copy(args)
    a.backend, a.dummy_from_cell = "dummy", True
    return common.build_clamp(a, cell)


def train(arms, data, args, *, rec=None, rows=None, stop_at=None, label="",
          interruptible=False):
    """Interleaved training. Returns the trials done per arm. ``stop_at()``
    True ends it early; so does Ctrl-C if ``interruptible``."""
    X, Y = data["train"]
    seen = 0
    t0 = time.time()

    def monitor():
        acc = test_interleaved(arms, data["monitor"], "monitor", args.seed, seen, rec)
        print(f"{label}trials {seen:5d}  " + "  ".join(f"{k} {v:.2f}" for k, v in acc.items())
              + f"   ({(time.time() - t0) / 60:.1f} min)", flush=True)
        if rows is not None:
            rows.extend(dict(arm=k, trials=seen, monitor_acc=v) for k, v in acc.items())

    try:
        monitor()
        for step, i in enumerate(range(0, args.trials, args.batch_size)):
            if stop_at is not None and stop_at():
                print(f"{label}stopping training at {seen} trials to leave time for the final test")
                break
            x, y = X[i:min(i + args.batch_size, args.trials)], Y[i:min(i + args.batch_size, args.trials)]
            for a in (arms if step % 2 == 0 else arms[::-1]):
                logits, tr = a.train_batch(x, y, step)
                if rec is not None:
                    rec.add_trial(a.name, "train", seen, x, y, logits, tr)
            before, seen = seen, seen + len(y)
            if seen // args.refit_every > before // args.refit_every:
                for a in arms:
                    if a.learn_encoder:                         # one such arm per clamp
                        a.refit()
            if seen // args.monitor_every > before // args.monitor_every and seen < args.trials:
                monitor()
        monitor()
    except KeyboardInterrupt:
        if not interruptible:
            raise
        print(f"\n[interrupt] training stopped at {seen} trials; final test next "
              f"(Ctrl-C again to save and stop)")
    return seen


@torch.no_grad()
def repeat_currents(arm, data, args, rec, seen):
    """Inject the currents of some final-test trials again and again, shuffled."""
    X, Y = data["final"]
    pick = torch.cat([torch.nonzero(Y == c)[:args.n_repeat, 0] for c in range(len(args.digits))])
    torch.manual_seed(args.seed + 77)
    drive, S = arm.net.drive(X[pick])
    I = arm.net.squash(drive)
    rng = np.random.default_rng(args.seed)
    for _ in range(args.repeats):
        order = rng.permutation(len(pick))
        for j in np.array_split(order, max(1, len(order) // 10)):
            out = arm.net.daq(I[:, j])
            tr = dict(I=I[:, j], V=out.V, spikes=out.spikes, baseline=out.baseline,
                      unit_spikes=S[:, j])
            rec.add_trial(arm.name, "repeat", seen, X[pick[j]], Y[pick[j]],
                          arm.net.head(arm.net.features(out)), tr, item=pick[j].numpy())


def main():
    args = parse_args()
    if args.summarise:
        summarise(args.summarise)
        return
    cell, src = resolve(args)
    torch.set_num_threads(2)            # small tensors: 16 threads are slower than 1
    torch.manual_seed(args.seed)
    ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    base = os.path.join(common.out_dir(args.out_dir), f"{ts}_compare")
    os.makedirs(os.path.dirname(base), exist_ok=True)
    data = load_images(args)
    config = dict(vars(args))

    on_cell = [a for a in ARMS if a in args.arms and a != "model"]
    per_trial = (args.num_steps * common.DT_MS + args.settle_ms) / 1000.0
    n_fin, n_mon = len(data["final"][1]), len(data["monitor"][1])
    end_s = per_trial * 1.1 * (n_fin * len(args.arms) + (
        args.n_repeat * len(args.digits) * args.repeats if "neuron" in args.arms else 0))
    n_tests = args.trials // args.monitor_every + 2
    train_s = len(on_cell) * per_trial * (args.trials * 1.25 + n_mon * n_tests * 1.1)
    print(f"[cell] {cell['source']}: R={cell['R_MOhm']:.0f} MOhm  tau={cell['tau_ms']:.0f} ms  "
          f"rheobase={cell['rheobase_pA']:.0f} pA  spike_thresh={args.spike_thresh_mV:.0f} mV")
    print(f"[drive] synaptic only, no holding current; rail +{args.max_abs_pA:.0f} pA "
          f"({src.get('max_abs_pA')}) / -{args.neg_abs_pA:.0f} pA ({src.get('neg_abs_pA')})")
    print(f"[budget] cell in the loop ~{(train_s + end_s) / 60:.0f} min: training "
          f"{train_s / 60:.1f}, final test and repeats {end_s / 60:.1f}"
          + (f"; cap {args.max_cell_min:g} min" if args.max_cell_min else ""))

    # One random network, scaled to a working start; every arm begins as a copy.
    stand_in = stand_in_clamp(args, cell)
    start = build_net(config, stand_in)
    info = start.tune_(data["tune"], net_pA=args.start_pA, unit_hz=args.unit_hz)
    print("[start] " + "  ".join(f"{k} {v:.0f}" for k, v in info.items()))
    init = copy.deepcopy(start.state_dict())
    rows, arms = [], {}
    model_on_stand_in = None
    try:
        if "model" in args.arms:
            start.load_state_dict(init)
            arms["model"] = Arm("model", start, args)
            print("[model] training the control network on the stand-in. The other networks "
                  "do not start from it; they train on the cell, from the random start")
            train([arms["model"]], data, args, rows=rows, label="[model] ")
            model_on_stand_in = test_interleaved([arms["model"]], data["final"], "final",
                                                 args.seed, args.trials)["model"]
            print(f"[model] final test on the stand-in: {model_on_stand_in:.3f}")
    finally:
        stand_in.close()

    clamp = common.build_clamp(args, cell, runtime_s=2 * (train_s + end_s))
    if args.backend == "dummy" and args.dummy_cell:
        import ni_torch_dummy
        ni_torch_dummy.set_cell(**common.lif_from_cell(common.load_cell(args.dummy_cell)))
        print(f"[dummy] the 'living' cell is shaped from {args.dummy_cell}")
    t0 = time.time()
    rec = Recorder(t0)
    cap = (args.max_cell_min or 0) * 60
    seen = 0
    try:
        for name in on_cell:
            net = build_net(config, clamp)
            net.load_state_dict(init)
            arms[name] = Arm(name, net, args)
        if "model" in arms:
            arms["model"].net.daq = clamp
        if on_cell:
            print(f"[daq] backend={clamp.backend_name}; Ctrl-C skips to the final test")
            stop = (lambda: time.time() - t0 + end_s > cap) if cap else None
            seen = train([arms[n] for n in on_cell], data, args, rec=rec, rows=rows,
                         stop_at=stop, interruptible=True)
        for a in arms.values():
            if len(a.buf) and a.name == "neuron":
                for line in count_report(a.buf, args.digits)[0]:
                    print(line)
        acc = test_interleaved([arms[n] for n in ARMS if n in arms], data["final"], "final",
                               args.seed, seen, rec)
        print("[final] " + "  ".join(f"{k} {v:.3f}" for k, v in acc.items()))
        if args.n_repeat and args.repeats and "neuron" in arms:
            repeat_currents(arms["neuron"], data, args, rec, seen)
    except KeyboardInterrupt:
        print("\n[interrupt] stopping; saving what there is")
    finally:
        clamp.close()                                       # cell out of the loop first
        print(f"[daq] closed after {(time.time() - t0) / 60:.1f} min")
        config.update(model_on_stand_in=model_on_stand_in, trials_done=seen)
        with open(base + "_config.json", "w") as f:
            json.dump(config, f, indent=2)
        torch.save(dict(init=init, config=config,
                        **{n: a.net.state_dict() for n, a in arms.items()}), base + "_nets.pt")
        if rows:
            with open(base + "_metrics.csv", "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(rows)
        path = rec.save(base + "_traces.npz", dt_ms=common.DT_MS, digits=list(args.digits),
                        arms=list(ARMS), phases=list(PHASES), config=json.dumps(config))
        print(f"[save] {base}_*")
    if path:
        summarise(path)


# ---------------------------------------------------------------------------
# Summary (offline)
# ---------------------------------------------------------------------------

def boot(v, n: int = 10000):
    """Mean and 95% bootstrap interval; ``v`` has one value per image."""
    v = np.asarray(v, float)
    m = v[np.random.default_rng(0).integers(0, len(v), (n, len(v)))].mean(1)
    return [round(float(q), 3) for q in (v.mean(), *np.percentile(m, [2.5, 97.5]))]


def summarise(path: str) -> dict:
    """Accuracies, paired differences and the swap test from a saved run."""
    base = path[:-len("_traces.npz")]
    d = np.load(path)
    cfg = json.loads(str(d["config"]))
    cell = common.load_cell(cfg["cell"])
    phase = lambda p: d["phase"] == PHASES.index(p)
    out = dict(run=os.path.basename(base), cell=cfg["cell"], trials=cfg["trials_done"],
               model_on_stand_in=cfg["model_on_stand_in"])

    # Final test: one answer per image and network.
    right = {}
    for k, name in enumerate(ARMS):
        m = phase("final") & (d["arm"] == k)
        if m.any():
            o = np.argsort(d["item"][m])
            right[name] = dict(ok=(d["pred"][m] == d["label"][m])[o], y=d["label"][m][o])
            out[name] = dict(accuracy=boot(right[name]["ok"]), per_digit={
                str(g): round(float(right[name]["ok"][right[name]["y"] == c].mean()), 3)
                for c, g in enumerate(cfg["digits"]) if (right[name]["y"] == c).any()})
    for other in ("decoder", "model"):
        if "neuron" in right and other in right:
            n = min(len(right["neuron"]["ok"]), len(right[other]["ok"]))   # if interrupted
            out[f"neuron_minus_{other}"] = boot(right["neuron"]["ok"][:n].astype(float)
                                                - right[other]["ok"][:n])

    # Swap: the neuron network's recorded currents into the stand-in, same decoder.
    if "neuron" in right:
        clamp = stand_in_clamp(argparse.Namespace(**cfg), cell)
        try:
            net = build_net(cfg, clamp)
            net.load_state_dict(torch.load(base + "_nets.pt", map_location="cpu")["neuron"])

            def swap(m):
                with torch.no_grad():
                    o = clamp(torch.tensor(d["I_pA"][m]).T)
                    return net.head(net.features(o)).argmax(1).numpy()

            m = phase("final") & (d["arm"] == ARMS.index("neuron"))
            p = swap(m)
            out["swap"] = dict(stand_in_accuracy=boot(p == d["label"][m]),
                               same_answer_as_neuron=boot(p == d["pred"][m]))
            m = phase("repeat")
            if m.any():
                item, pred, n_spk = d["item"][m], d["pred"][m], d["spikes"][m].sum(1)
                s = swap(m)
                self_, count, cross = [], [], []
                for i in np.unique(item):
                    q = np.flatnonzero(item == i)
                    if len(q) > 1:
                        iu = np.triu_indices(len(q), 1)
                        self_.append((pred[q][:, None] == pred[q][None])[iu].mean())
                        count.append((n_spk[q][:, None] == n_spk[q][None])[iu].mean())
                        cross.append((pred[q] == s[q]).mean())
                if self_:
                    out["repeats"] = dict(neuron_vs_itself=boot(self_), neuron_vs_stand_in=boot(cross),
                                          same_spike_count=boot(count))
        finally:
            clamp.close()
    b = d["baseline_mV"]
    out["health"] = dict(rest_first_mV=round(float(np.median(b[:30])), 1),
                         rest_last_mV=round(float(np.median(b[-30:])), 1),
                         minutes=round(float(d["t_s"][-1]) / 60, 1))
    with open(base + "_summary.json", "w") as f:
        json.dump(out, f, indent=2)
    print("[summary] mean [95% interval over images]")
    for k, v in out.items():
        print(f"  {k}: {v}")
    plot_summary(base, out)
    return out


def plot_summary(base: str, out: dict):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = dict(neuron="#257de0", decoder="#8c8c8c", model="#f47230")
    fig, ax = plt.subplots(1, 2, figsize=(8, 3), width_ratios=[2, 1])
    if os.path.exists(base + "_metrics.csv"):
        rows = list(csv.DictReader(open(base + "_metrics.csv")))
        for name in ARMS:
            r = [(int(q["trials"]), 100 * float(q["monitor_acc"])) for q in rows if q["arm"] == name]
            if r:
                ax[0].plot(*zip(*r), "-o", ms=4, color=col[name], label=name
                           + (" (control: never trains on the cell)" if name == "model" else ""))
        ax[0].legend(frameon=False)
    ax[0].set(xlabel="Training trials", ylabel="Correct (%)", ylim=(0, 102),
              title="During training (monitor images)")
    names = [n for n in ARMS if n in out]
    for i, n in enumerate(names):
        m, lo, hi = (100 * v for v in out[n]["accuracy"])
        ax[1].bar(i, m, 0.5, color=col[n])
        ax[1].plot([i, i], [lo, hi], color="k", lw=1)
        ax[1].annotate(f"{m:.0f}", (i, hi), (0, 2), textcoords="offset points", ha="center")
    ax[1].set(xticks=range(len(names)), xticklabels=names, ylim=(0, 110),
              title="Final test on the cell")
    for a in ax:
        a.axhline(100 / len(next(iter(out[n]["per_digit"] for n in names), [1])), color="#666666",
                  lw=1, ls="--")
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(base + "_summary.png", dpi=130)
    plt.close(fig)
    print(f"[save] {base}_summary.png")


if __name__ == "__main__":
    main()
