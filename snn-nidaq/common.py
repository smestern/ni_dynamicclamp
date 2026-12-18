"""Shared CLI flags, presets and builders for the snn-nidaq scripts.

Resolution order for every setting is: explicit CLI flag, then the
checkpoint's stored config (debug/eval only), then the cell calibration
JSON (cell-dependent values only), then ``PRESETS[backend]``, then
``DEFAULTS``.
"""
from __future__ import annotations

import argparse
import json
import os
import time
from collections import defaultdict
from typing import Optional

import numpy as np
import torch

from cell_twin import CellTwin, DEFAULT_TWIN, RearmingTwin

HERE = os.path.dirname(os.path.abspath(__file__))
DT_MS = 0.1

# Cell description used when no calibration JSON is given. Matches the
# ni_torch_dummy LIF; calibrate_cell.py writes the same keys.
DEFAULT_CELL = dict(DEFAULT_TWIN, V_rest_mV=-70.0, ap_thresh_mV=-50.0,
                    spike_detect_mV=-20.0, source="default (dummy LIF)")

# The dummy is shaped like a typical rig cell (~700 MOhm; cell 2 of
# 2026-12-11) unless --cell / --no-dummy-from-cell say otherwise.
TYPICAL_CELL = "cells/typical_700MOhm.json"

PRESETS = {
    "dummy": dict(epochs=10, num_steps=1000, n_per_class=200, n_per_class_test=50,
                  batch_size=16, lr=1e-3, grad_clip=1.0, cell=TYPICAL_CELL,
                  dummy_from_cell=True),
    "real": dict(epochs=30, num_steps=1000, n_per_class=20, n_per_class_test=10,
                 batch_size=1, lr=3e-4, grad_clip=None, max_cell_min=30.0),
}

# Fallbacks for everything not in a preset. Model-shape keys also come
# back from a checkpoint's config.
DEFAULTS = dict(
    num_hidden=64, digits=[0, 1, 7], enc_dt_ms=1.0, n_bins=10,
    gain_pA=50.0, bias_pA=None, max_abs_pA=500.0, learn_decay=False,
    grad_mode="twin", settle_ms=50.0, spike_thresh_mV=None,
    scalefactor_in=0.1, scalefactor_out=1 / 0.5,
    ai_chan="Dev1/ai0", ao_chan="Dev1/ao0", num_steps=1000, i_penalty=0.0,
    rail_penalty=1.0, max_cell_min=0.0, readout="spikes", neg_abs_pA=None,
    neg_mV=25.0, dummy_from_cell=False,
    replay=True, replay_steps=4, replay_epoch_steps=200, replay_window=3,
    replay_batch=32, head_lr=1e-3, twin_refit=True,
)
MODEL_KEYS = ("num_hidden", "digits", "enc_dt_ms", "n_bins", "num_steps",
              "max_abs_pA", "learn_decay", "readout", "gain_pA", "neg_abs_pA")

# Input resistance the default operating point (gain_pA, max_abs_pA) is
# meant for: the 150 MOhm default dummy LIF. See resolve_operating_point().
REF_R_MOHM = float(DEFAULT_TWIN["R_MOhm"])
OP_KEYS = ("gain_pA", "max_abs_pA", "neg_abs_pA")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def add_rig_args(p: argparse.ArgumentParser):
    g = p.add_argument_group("rig / cell")
    g.add_argument("--backend", choices=tuple(PRESETS), default="dummy")
    g.add_argument("--cell", type=str, default=None,
                   help="Calibration JSON from calibrate_cell.py (sets the twin, the "
                        "operating point and the spike threshold). Dummy default: "
                        f"{TYPICAL_CELL}; 'none' = the built-in 150 MOhm LIF description.")
    g.add_argument("--dummy-from-cell", action=argparse.BooleanOptionalAction, default=None,
                   help="Dummy backend: shape the LIF like --cell (R, tau, rest, rheobase, "
                        "f-I via the refractory period; no depolarization block). "
                        "Default on for the dummy preset.")
    g.add_argument("--spike-thresh-mV", type=float, default=None,
                   help="Spike onset threshold on raw V. Default: cell JSON, else -20.")
    g.add_argument("--scale-to-cell", action=argparse.BooleanOptionalAction, default=True,
                   help="Derive the operating point from the cell (default on). Spikes "
                        "readout: positive rail = the cell's f-I peak (rail_pA), negative "
                        "rail = --neg-mV / R, gain unchanged. V readouts: gain and rails "
                        "scaled by R_trained / R_cell. CLI values are never changed.")
    g.add_argument("--settle-ms", type=float, default=None,
                   help="0 pA before each trial so the cell returns to rest (default 50).")
    g.add_argument("--ai-chan", type=str, default=None)
    g.add_argument("--ao-chan", type=str, default=None)
    # Amplifier gains: wiring, not style (see AGENTS.md).
    g.add_argument("--scalefactor-in", type=float, default=None,
                   help="AI volts -> membrane volts (default 0.1 = 10x Vm output).")
    g.add_argument("--scalefactor-out", type=float, default=None,
                   help="nA -> AO volts (default 2 = 0.5 nA/V command).")


def add_model_args(p: argparse.ArgumentParser):
    g = p.add_argument_group("model")
    g.add_argument("--num-steps", type=int, default=None,
                   help="DAQ steps per sample (dt=0.1 ms). Preset: 1000 = 100 ms.")
    g.add_argument("--num-hidden", type=int, default=None)
    g.add_argument("--digits", type=int, nargs="+", default=None)
    g.add_argument("--enc-dt-ms", type=float, default=None,
                   help="Encoder time step (default 1.0 ms, zero-order hold to DAQ dt).")
    g.add_argument("--n-bins", type=int, default=None,
                   help="Readout time bins (default 10).")
    g.add_argument("--gain-pA", type=float, default=None,
                   help="Bottleneck gain, pA per unit of the encoder output. Default: the "
                        "checkpoint's, else 50, scaled to the cell (--scale-to-cell). A "
                        "value given here is used as is.")
    g.add_argument("--bias-pA", type=float, default=None,
                   help="Bottleneck offset (operating point). Default: the cell's rheobase.")
    g.add_argument("--max-abs-pA", type=float, default=None,
                   help="Hard tanh limit on the current (safety rail). Default: the "
                        "checkpoint's, else 500, scaled to the cell (--scale-to-cell). A "
                        "value given here is used as is.")
    g.add_argument("--neg-abs-pA", type=float, default=None,
                   help="Separate limit for hyperpolarizing current. Default (spikes "
                        "readout): --neg-mV / R_cell; otherwise --max-abs-pA. Keeps a "
                        "high-R cell from being slammed down.")
    g.add_argument("--neg-mV", type=float, default=None,
                   help="Spikes readout: size the negative rail to this many mV of "
                        "passive hyperpolarization (default 25, about 36 pA at 700 MOhm).")
    g.add_argument("--readout", choices=("spikes", "both", "voltage"), default=None,
                   help="Readout features per time bin: spike counts only (default), "
                        "plus mean V (the pre-2026-12-11 model), or V only.")
    g.add_argument("--learn-decay", action="store_true", default=None,
                   help="Learn encoder decays (projected below 1).")
    g.add_argument("--grad-mode", choices=("twin", "surrogate", "detach"), default=None,
                   help="Gradient through the cell (default twin).")


def resolve(args: argparse.Namespace, *sources: Optional[dict]) -> argparse.Namespace:
    """Fill ``None`` attributes of ``args`` from ``sources`` in order, then DEFAULTS."""
    for src in (*sources, DEFAULTS):
        if not src:
            continue
        for k, v in src.items():
            if getattr(args, k, None) is None and v is not None:
                setattr(args, k, v)
    return args


# ---------------------------------------------------------------------------
# Cell calibration
# ---------------------------------------------------------------------------

def load_cell(path: Optional[str]) -> dict:
    """Calibration JSON -> cell dict (missing keys from DEFAULT_CELL).
    ``None``, ``''`` or ``'none'`` give the built-in description. Relative
    paths are tried from the working directory, then from this folder."""
    cell = dict(DEFAULT_CELL)
    if path and path.lower() != "none":
        if not os.path.exists(path) and not os.path.isabs(path):
            alt = os.path.join(HERE, path)
            path = alt if os.path.exists(alt) else path
        with open(path) as f:
            cell.update({k: v for k, v in json.load(f).items() if v is not None})
        cell["source"] = path
    return cell


def cell_from_file(cell: dict) -> bool:
    return cell.get("source") != DEFAULT_CELL["source"]


def explicit_op(args: argparse.Namespace) -> set:
    """Operating-point keys given on the command line. Call before :func:`resolve`."""
    return {k for k in OP_KEYS + ("bias_pA",) if getattr(args, k, None) is not None}


def trained_R_MOhm(config: Optional[dict]) -> float:
    """Input resistance of the cell a checkpoint's gain/rail were used on."""
    config = config or {}
    if config.get("cell_R_MOhm"):
        return float(config["cell_R_MOhm"])
    # Older runs recorded only the calibration path (dummy runs: the dummy LIF).
    if config.get("backend") == "real" and config.get("cell") and os.path.exists(config["cell"]):
        return float(load_cell(config["cell"])["R_MOhm"])
    return REF_R_MOHM


def resolve_operating_point(args: argparse.Namespace, cell: dict,
                            ckpt_config: Optional[dict], explicit: set) -> dict:
    """Fit ``gain_pA`` / ``max_abs_pA`` / ``neg_abs_pA`` to the cell.

    Keys in ``explicit`` (given on the command line) are never changed.
    With ``--no-scale-to-cell`` the checkpoint / default values are used as
    they are. Otherwise:

    * ``readout="spikes"``: the positive rail is the cell's f-I peak
      (``rail_pA`` from calibrate_cell.py), so the network cannot push a
      class into depolarization block, where more current gives fewer
      spikes and the twin's gradient points the wrong way. The negative
      rail is ``neg_mV / R``: a silent class needs only a little
      hyperpolarization. The gain is not scaled; classes are coded by
      spike count, which depends on the f-I curve, not on R. A cell JSON
      without ``rail_pA`` (calibrated before 2026-12-12) falls back to
      R-scaling and adds a warning.
    * ``readout="both"/"voltage"``: everything is scaled by
      ``R_trained / R_cell`` so the cell sees the voltage swings the
      weights were trained on.

    Records ``args.cell_R_MOhm``. Returns ``{key: source}`` for
    :func:`format_drive`; a ``"warning"`` entry is set if the fallback was
    taken.
    """
    ckpt_config = ckpt_config or {}
    R_cell = float(cell["R_MOhm"])
    args.cell_R_MOhm = R_cell
    src = {}
    for key in OP_KEYS:
        if key in explicit:
            src[key] = "CLI"
        elif getattr(args, key, None) is not None:
            src[key] = "checkpoint" if ckpt_config.get(key) is not None else "default"
    src["bias_pA"] = "CLI" if "bias_pA" in explicit else (
        "cell rheobase" if cell_from_file(cell) else "default rheobase")
    if not getattr(args, "scale_to_cell", True):
        return src

    spikes = getattr(args, "readout", "spikes") == "spikes"
    k = trained_R_MOhm(ckpt_config) / R_cell
    to_scale = [kk for kk in OP_KEYS if kk not in explicit and getattr(args, kk, None) is not None]
    if spikes:
        to_scale = []
        if "max_abs_pA" not in explicit:
            if cell.get("rail_pA"):
                args.max_abs_pA = float(cell["rail_pA"])
                src["max_abs_pA"] = "cell f-I peak"
            else:
                to_scale.append("max_abs_pA")
                if cell_from_file(cell):
                    src["warning"] = (f"{cell['source']} has no rail_pA: positive rail "
                                      f"R-scaled. Re-run calibrate_cell.py --from-traces "
                                      f"on its _traces.npz, or pass --max-abs-pA.")
        if "neg_abs_pA" not in explicit:
            neg_mV = float(getattr(args, "neg_mV", None) or DEFAULTS["neg_mV"])
            args.neg_abs_pA = neg_mV * 1000.0 / R_cell              # mV / MOhm = nA
            src["neg_abs_pA"] = f"{neg_mV:g} mV / {R_cell:.0f} MOhm"
    for key in to_scale:
        setattr(args, key, float(getattr(args, key)) * k)
        if k != 1.0:
            src[key] = f"{src[key]} x{k:.3g} (R {trained_R_MOhm(ckpt_config):.0f}/{R_cell:.0f})"
    if spikes and "neg_abs_pA" not in explicit and args.max_abs_pA is not None:
        args.neg_abs_pA = min(args.neg_abs_pA, float(args.max_abs_pA))
    return src


def format_drive(args: argparse.Namespace, src: dict) -> str:
    """One-line summary of the operating point and where each value came from."""
    neg = args.neg_abs_pA if getattr(args, "neg_abs_pA", None) is not None else args.max_abs_pA
    return (f"[drive] bias={args.bias_pA:.1f} pA ({src.get('bias_pA', '?')})  "
            f"gain={args.gain_pA:.1f} pA ({src.get('gain_pA', '?')})  "
            f"rail=+{args.max_abs_pA:.0f} pA ({src.get('max_abs_pA', '?')}) "
            f"/ -{neg:.0f} pA ({src.get('neg_abs_pA', 'same as +')})  "
            f"readout={args.readout}")


def lif_from_cell(cell: dict) -> dict:
    """``ni_torch_dummy.set_cell`` kwargs for an LIF shaped like ``cell``.

    R, tau and rest come straight from the calibration. The threshold puts
    the LIF's rheobase at the cell's (``vth = EL + R * rheobase``), and the
    refractory period sets the rate at twice rheobase to the calibrated one
    (``1 / rate = t_ref + tau * ln 2``), which also caps the rate the way
    the cell's slow repolarization does. There is no depolarization block.
    """
    R = float(cell["R_MOhm"]) * 1e6
    tau = float(cell["tau_ms"]) * 1e-3
    EL = float(cell.get("V_rest_mV", -70.0)) * 1e-3
    rheo = float(cell["rheobase_pA"])
    vth = EL + R * rheo * 1e-12
    raw = cell.get("raw") or {}
    rate2 = None
    if raw.get("amps_pA") and raw.get("rates_Hz"):
        rate2 = float(np.interp(2 * rheo, raw["amps_pA"], raw["rates_Hz"]))
    if not rate2 or rate2 <= 0:
        rate2 = float(cell.get("fI_slope_linear_Hz_per_pA")
                      or cell.get("fI_slope_Hz_per_pA") or 0.2) * rheo
    t_ref = float(np.clip(1.0 / rate2 - tau * np.log(2.0), 2e-3, 50e-3))
    return dict(R=R, tau=tau, EL=EL, vth=vth, vreset=EL, t_ref=t_ref)


def apply_cell(args: argparse.Namespace, cell: dict) -> argparse.Namespace:
    """Cell-dependent defaults (run after the CLI and checkpoint, before presets)."""
    if args.spike_thresh_mV is None:
        args.spike_thresh_mV = float(cell["spike_detect_mV"])
    if getattr(args, "bias_pA", None) is None:
        args.bias_pA = float(cell["rheobase_pA"])
    return args


# ---------------------------------------------------------------------------
# Builders
# ---------------------------------------------------------------------------

def build_clamp(args, cell: dict, *, runtime_s: float = 2.0, grad_mode=None):
    from ni_torch_layer import NiDAQClampLayer
    if args.backend == "dummy":
        import ni_torch_dummy  # on sys.path via ni_torch_layer
        if getattr(args, "dummy_from_cell", False) and cell_from_file(cell):
            ni_torch_dummy.set_cell(**lif_from_cell(cell))
        else:
            ni_torch_dummy.reset_cell()
    twin = CellTwin.from_cell(DT_MS, cell)
    if getattr(args, "rearm", None):
        with open(os.path.join(HERE, args.rearm)) as f:
            twin = RearmingTwin(DT_MS, rearm=json.load(f), **twin.params)
    return NiDAQClampLayer(
        dt_ms=DT_MS,
        scalefactor_in=args.scalefactor_in,
        scalefactor_out=args.scalefactor_out,
        runtime=max(2.0, runtime_s),
        ai_chan=args.ai_chan,
        ao_chan=args.ao_chan,
        spike_thresh_mV=args.spike_thresh_mV,
        settle_ms=args.settle_ms,
        grad_mode=grad_mode or args.grad_mode,
        twin=twin,
        use_dummy=args.backend == "dummy",
    )


def build_model(args, clamp):
    from classifier_model import SNN_DAQ_Classifier
    return SNN_DAQ_Classifier(
        daq=clamp,
        num_hidden=args.num_hidden,
        num_classes=len(args.digits),
        num_steps=args.num_steps,
        enc_dt_ms=args.enc_dt_ms,
        n_bins=args.n_bins,
        bias_pA=args.bias_pA,
        gain_pA=args.gain_pA,
        max_abs_pA=args.max_abs_pA,
        learn_decay=bool(args.learn_decay),
        readout=args.readout,
        neg_abs_pA=getattr(args, "neg_abs_pA", None),
    )


def daq_seconds(n_trials: int, num_steps: int, settle_ms: float) -> float:
    """Cell time for ``n_trials`` samples, settle windows included."""
    return n_trials * (num_steps * DT_MS + settle_ms) / 1000.0


# Wall-clock / cell-time ratio at batch size 1: the encoder forward and the
# backward pass add ~21 ms per 150 ms sample (measured on the dummy, where
# the cell itself costs ~0.25 ms). The cell sits at 0 pA during that time.
WALL_PER_CELL_S = 1.15


# ---------------------------------------------------------------------------
# Checkpoints
# ---------------------------------------------------------------------------

def save_checkpoint(path: str, model: torch.nn.Module, config: dict):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    torch.save({"state_dict": model.state_dict(), "config": config}, path)


def load_checkpoint(path: str):
    """Return ``(state_dict, config)``.

    Accepts the ``{"state_dict", "config"}`` format and the older bare
    ``state_dict``. For the bare format the config comes from the sibling
    ``<ts>_config.json`` if there is one.
    """
    obj = torch.load(path, map_location="cpu")
    if isinstance(obj, dict) and "state_dict" in obj:
        state, config = dict(obj["state_dict"]), dict(obj.get("config") or {})
    else:
        state, config = dict(obj), {}
        for suffix in ("_classifier.pt", "_best.pt"):
            if path.endswith(suffix):
                cfg_path = path[:-len(suffix)] + "_config.json"
                if os.path.exists(cfg_path):
                    with open(cfg_path) as f:
                        config = json.load(f)
    # Checkpoints before 2026-12-11 stored the rail as a buffer, so loading
    # them silently overrode --max-abs-pA. Move it into the config, where
    # the CLI wins.
    legacy_rail = state.pop("max_abs_pA", None)
    if legacy_rail is not None and "max_abs_pA" not in config:
        config["max_abs_pA"] = float(legacy_rail)
    # Checkpoints before 2026-12-11 read out V and spikes.
    config.setdefault("readout", "both")
    return state, config


def model_config(config: dict) -> dict:
    """Subset of a stored config that fixes the model's shape."""
    return {k: config[k] for k in MODEL_KEYS if k in config}


def out_dir(path: str) -> str:
    return path if os.path.isabs(path) else os.path.join(HERE, path)


# ---------------------------------------------------------------------------
# Raw trace recording
# ---------------------------------------------------------------------------

class TraceRecorder:
    """Keeps every trial the cell sees (train and test passes) for later analysis.

    :meth:`save` writes one ``.npz`` with one row per trial:

    ==============  ===========  ==============================================
    ``V_mV``        (N, T) f32   raw membrane V over the stimulus window
    ``I_pA``        (N, T) f32   commanded current
    ``spikes``      (N, T) u8    detected spike onsets
    ``baseline_mV`` (N,)   f32   pre-trial rest (last 10 ms of the settle window)
    ``label``       (N,)   i16   class index; the digit is ``digits[label]``
    ``pred``        (N,)   i16   model prediction for that pass
    ``epoch``       (N,)   i16   0 = eval-only pass before training
    ``split``       (N,)   u8    0 = train pass, 1 = test pass
    ``t_s``         (N,)   f32   seconds since the DAQ started (cell-health drift)
    ``image``       (N, 784) u8  the input image, 0..255
    ==============  ===========  ==============================================

    plus scalars or metadata passed to :meth:`save` (``dt_ms``, ``digits``,
    ``config`` as JSON). A 100 ms trial is about 9 KB uncompressed.
    """

    def __init__(self, t0: Optional[float] = None):
        self.t0 = time.time() if t0 is None else t0
        self.rows = defaultdict(list)

    def add(self, epoch: int, split: str, x, y, logits, tr: dict):
        B = int(y.numel())
        r = self.rows
        r["V_mV"].append((tr["V"].detach().reshape(-1, B).T * 1e3).float().cpu().numpy())
        r["I_pA"].append(tr["I"].detach().reshape(-1, B).T.float().cpu().numpy())
        r["spikes"].append(tr["spikes"].detach().reshape(-1, B).T.cpu().numpy().astype(np.uint8))
        r["baseline_mV"].append((tr["baseline"].detach().reshape(B) * 1e3).float().cpu().numpy())
        r["label"].append(y.detach().reshape(B).cpu().numpy().astype(np.int16))
        r["pred"].append(logits.detach().argmax(1).cpu().numpy().astype(np.int16))
        r["epoch"].append(np.full(B, epoch, np.int16))
        r["split"].append(np.full(B, 1 if split == "test" else 0, np.uint8))
        r["t_s"].append(np.full(B, time.time() - self.t0, np.float32))
        img = (x.detach().reshape(B, -1).clamp(0, 1) * 255).round().to(torch.uint8)
        r["image"].append(img.cpu().numpy())

    def hook(self, epoch: int, split: str):
        """A ``record(x, y, logits, tr)`` callback for :func:`classifier_model.evaluate`."""
        return lambda x, y, logits, tr: self.add(epoch, split, x, y, logits, tr)

    def __len__(self) -> int:
        return sum(len(a) for a in self.rows["label"])

    def save(self, path: str, **meta) -> Optional[str]:
        if not len(self):
            return None
        arrays = {k: np.concatenate(v) for k, v in self.rows.items()}
        arrays.update({k: np.asarray(v) for k, v in meta.items()})
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        np.savez_compressed(path, **arrays)
        return path
