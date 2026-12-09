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
from typing import Optional

import torch

from cell_twin import CellTwin, DEFAULT_TWIN

HERE = os.path.dirname(os.path.abspath(__file__))
DT_MS = 0.1

# Cell description used when no calibration JSON is given. Matches the
# ni_torch_dummy LIF; calibrate_cell.py writes the same keys.
DEFAULT_CELL = dict(DEFAULT_TWIN, V_rest_mV=-70.0, ap_thresh_mV=-50.0,
                    spike_detect_mV=-20.0, source="default (dummy LIF)")

PRESETS = {
    "dummy": dict(epochs=10, num_steps=1000, n_per_class=200, n_per_class_test=50,
                  batch_size=16, lr=1e-3, grad_clip=1.0),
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
    rail_penalty=1.0, max_cell_min=0.0,
)
MODEL_KEYS = ("num_hidden", "digits", "enc_dt_ms", "n_bins", "num_steps",
              "max_abs_pA", "learn_decay")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def add_rig_args(p: argparse.ArgumentParser):
    g = p.add_argument_group("rig / cell")
    g.add_argument("--backend", choices=tuple(PRESETS), default="dummy")
    g.add_argument("--cell", type=str, default=None,
                   help="Calibration JSON from calibrate_cell.py (sets the twin, "
                        "default bias and spike threshold).")
    g.add_argument("--spike-thresh-mV", type=float, default=None,
                   help="Spike onset threshold on raw V. Default: cell JSON, else -20.")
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
                   help="Bottleneck gain, pA per unit of the encoder output (default 50).")
    g.add_argument("--bias-pA", type=float, default=None,
                   help="Bottleneck offset (operating point). Default: the cell's rheobase.")
    g.add_argument("--max-abs-pA", type=float, default=None,
                   help="Hard tanh limit on the current (safety rail, default 500).")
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
    cell = dict(DEFAULT_CELL)
    if path:
        with open(path) as f:
            cell.update({k: v for k, v in json.load(f).items() if v is not None})
        cell["source"] = path
    return cell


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
        twin=CellTwin.from_cell(DT_MS, cell),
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
        return obj["state_dict"], dict(obj.get("config") or {})
    config = {}
    for suffix in ("_classifier.pt", "_best.pt"):
        if path.endswith(suffix):
            cfg_path = path[:-len(suffix)] + "_config.json"
            if os.path.exists(cfg_path):
                with open(cfg_path) as f:
                    config = json.load(f)
    return obj, config


def model_config(config: dict) -> dict:
    """Subset of a stored config that fixes the model's shape."""
    return {k: config[k] for k in MODEL_KEYS if k in config}


def out_dir(path: str) -> str:
    return path if os.path.isabs(path) else os.path.join(HERE, path)
