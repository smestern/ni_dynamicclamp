"""PyTorch layer that puts the dynamic-clamped cell inside an autograd graph.

``NiDAQClampLayer(I) -> ClampOut(V, spikes, baseline)``:

* ``I``: current, ``(T,)`` or ``(T, B)``, in **pA**.
* ``V``: measured membrane potential, same shape, in **volts** (raw, never
  overwritten; the C proxy-spike latch is not used on this path).
* ``spikes``: 0/1 at each detected spike onset (upward crossing of
  ``spike_thresh_mV``, at most one per ``refractory_ms``).
* ``baseline``: ``(B,)`` resting V just before each trial, in volts.

Trial protocol: the B batch columns are recorded back to back in **one**
``run_step_loop`` call:

    [settle_0, I_0, settle_1, I_1, ..., settle_{B-1}, I_{B-1}, tail]

``settle`` is ``settle_ms`` of 0 pA, so the cell returns to rest and the
baseline can be measured. The 0 pA ``tail`` leaves the amplifier command
at 0 between forward passes, so the cell is not held at the last trial
current during the backward pass. The first sample of every call is
also the C side's time-resync step (it reads but does not write), which
lands harmlessly inside the first settle window.

Gradient modes (the DAQ itself is not differentiable):

* ``"detach"``: no gradient to ``I``.
* ``"surrogate"``: identity straight-through, ``dV/dI = 1``. Kept for
  comparison; spikes get no gradient.
* ``"twin"``: physics-aware training. The forward pass returns the measured
  values, and the backward pass uses a differentiable cell model
  (:class:`cell_twin.CellTwin`) for both V and spikes.

The C side keeps task handles in file-scope globals, so **only one
``NiDAQClampLayer`` may be live per process**.
"""
from __future__ import annotations

import atexit
import os
import sys
import warnings
from typing import NamedTuple, Optional

import numpy as np
import torch
import torch.nn as nn

_HERE = os.path.dirname(os.path.abspath(__file__))
_NI_DIR = os.path.abspath(os.path.join(_HERE, os.pardir, "ni_interface"))
if _NI_DIR not in sys.path:
    sys.path.insert(0, _NI_DIR)

from cell_twin import CellTwin  # noqa: E402


class ClampOut(NamedTuple):
    V: torch.Tensor          # (T,) / (T, B) volts
    spikes: torch.Tensor     # (T,) / (T, B) 0/1 onsets (twin mode: STE soft rate)
    baseline: torch.Tensor   # () / (B,) volts


def detect_spikes(V: np.ndarray, thresh_V: float, refractory_steps: int) -> np.ndarray:
    """Return a 0/1 array marking spike onsets in a 1-D voltage trace.

    An onset is an upward crossing of ``thresh_V``. Onsets closer than
    ``refractory_steps`` to the previous kept onset are dropped, which
    removes double counts from noise around the threshold.
    """
    V = np.asarray(V)
    out = np.zeros(V.shape, dtype=np.float64)
    if V.size == 0:
        return out
    above = V > thresh_V
    onsets = np.flatnonzero(above[1:] & ~above[:-1]) + 1
    if above[0]:
        onsets = np.concatenate(([0], onsets))
    if refractory_steps > 1 and onsets.size > 1:
        keep, last = [], -refractory_steps
        for i in onsets.tolist():
            if i - last >= refractory_steps:
                keep.append(i)
                last = i
        onsets = np.asarray(keep, dtype=np.int64)
    out[onsets] = 1.0
    return out


def _select_backend(use_dummy: bool):
    if use_dummy:
        import ni_torch_dummy as ni  # type: ignore
        return ni, "ni_torch_dummy"
    import ni_torch as ni  # type: ignore
    return ni, "ni_torch"


_active_layer: Optional["NiDAQClampLayer"] = None


def _atexit_cleanup():
    if _active_layer is not None:
        try:
            _active_layer.close()
        except Exception:
            pass


atexit.register(_atexit_cleanup)


class _StraightThrough(torch.autograd.Function):
    """Forward: return ``real`` exactly. Backward: send the gradient to ``proxy``."""

    @staticmethod
    def forward(ctx, proxy, real):
        return real.clone()

    @staticmethod
    def backward(ctx, grad):
        return grad, None


class NiDAQClampLayer(nn.Module):
    """``nn.Module`` wrapping the dynamic-clamp DAQ (or the dummy cell).

    Parameters
    ----------
    dt_ms : float
        Per-step time advance in ms; must match the upstream network.
    scalefactor_in, scalefactor_out : float
        Amplifier gains (wiring, see AGENTS.md).
    runtime : float
        Expected total DAQ seconds; only sizes the DEBUG build's buffer.
    ai_chan, ao_chan : str
        DAQmx channel strings.
    spike_thresh_mV, refractory_ms : float
        Spike onset detection on the raw trace.
    settle_ms : float
        0 pA before each trial (at least one step is always used).
    baseline_ms : float
        Window at the end of ``settle`` averaged into ``baseline``.
    grad_mode : {"detach", "surrogate", "twin"}
    twin : CellTwin, optional
        Model for ``grad_mode="twin"``; defaults to ``CellTwin(dt_ms)``.
    use_dummy : bool
        Use ``ni_torch_dummy`` instead of ``libni.so``. Falls back to it
        (with a warning) if ``libni.so`` is missing.
    """

    _VALID_GRAD_MODES = ("detach", "surrogate", "twin")

    def __init__(
        self,
        dt_ms: float,
        *,
        scalefactor_in: float = 0.1,
        scalefactor_out: float = 1 / 0.5,
        runtime: float = 1.0,
        ai_chan: str = "Dev1/ai0",
        ao_chan: str = "Dev1/ao0",
        spike_thresh_mV: float = -20.0,
        refractory_ms: float = 2.0,
        settle_ms: float = 50.0,
        baseline_ms: float = 10.0,
        grad_mode: str = "detach",
        twin: Optional[CellTwin] = None,
        use_dummy: bool = False,
    ):
        super().__init__()
        if grad_mode not in self._VALID_GRAD_MODES:
            raise ValueError(f"grad_mode must be one of {self._VALID_GRAD_MODES}, "
                             f"got {grad_mode!r}")
        global _active_layer
        if _active_layer is not None:
            raise RuntimeError(
                "Another NiDAQClampLayer is already active in this process. "
                "libni.so holds NI task handles in file-scope globals; "
                "call .close() on the existing layer first.")

        if not use_dummy and not os.path.exists(os.path.join(_NI_DIR, "libni.so")):
            warnings.warn(
                f"libni.so not found in {_NI_DIR}; falling back to ni_torch_dummy. "
                f"Build with `cd ni_interface && bash compile_cpp` for real DAQ.",
                RuntimeWarning)
            use_dummy = True
        self._ni, self._backend_name = _select_backend(use_dummy)

        self.dt_ms = float(dt_ms)
        self.grad_mode = grad_mode
        self.spike_thresh_mV = float(spike_thresh_mV)
        self.settle_ms = float(settle_ms)
        self._n_settle = max(1, int(round(settle_ms / self.dt_ms)))
        self._n_base = max(1, min(int(round(baseline_ms / self.dt_ms)), self._n_settle))
        self._n_refr = max(1, int(round(refractory_ms / self.dt_ms)))
        self._n_tail = max(1, int(round(1.0 / self.dt_ms)))    # 1 ms of 0 pA
        if grad_mode == "twin" and twin is None:
            twin = CellTwin(self.dt_ms)
        self.twin = twin

        self._ni.init_ni(dt_ms=self.dt_ms, scalefactor_in=scalefactor_in,
                         scalefactor_out=scalefactor_out, runtime=runtime,
                         ai_chan=ai_chan, ao_chan=ao_chan)
        self._closed = False
        _active_layer = self

    # ---- helpers ----

    @property
    def backend_name(self) -> str:
        return self._backend_name

    @property
    def backend(self):
        """The backend module (``ni_torch`` or ``ni_torch_dummy``)."""
        return self._ni

    def steps_per_call(self, T: int, B: int) -> int:
        """DAQ steps one forward of ``(T, B)`` takes (for time budgets)."""
        return B * (self._n_settle + T) + self._n_tail

    def _run_trials(self, I_np: np.ndarray):
        """``I_np`` (T, B) pA -> V (T, B), spikes (T, B), baseline (B,)."""
        T, B = I_np.shape
        ns = self._n_settle
        L = ns + T
        full = np.zeros(B * L + self._n_tail, dtype=np.float64)
        full[:B * L].reshape(B, L)[:, ns:] = I_np.T
        V_full, _ = self._ni.run_step_loop(full, dt_ms=self.dt_ms, t0=0.0,
                                           return_spikes=False)
        spk_full = detect_spikes(V_full, self.spike_thresh_mV * 1e-3, self._n_refr)
        Vt = V_full[:B * L].reshape(B, L)
        St = spk_full[:B * L].reshape(B, L)
        baseline = Vt[:, ns - self._n_base:ns].mean(axis=1)
        return (np.ascontiguousarray(Vt[:, ns:].T),
                np.ascontiguousarray(St[:, ns:].T),
                baseline)

    # ---- core ----

    def forward(self, I: torch.Tensor) -> ClampOut:
        if self._closed:
            raise RuntimeError("NiDAQClampLayer has been closed.")
        if I.dim() not in (1, 2):
            raise ValueError("NiDAQClampLayer expects (T,) or (T, B) input; "
                             f"got shape {tuple(I.shape)}")
        squeeze = I.dim() == 1
        I2 = I.unsqueeze(1) if squeeze else I

        V_np, S_np, b_np = self._run_trials(
            I2.detach().to(torch.float64).cpu().numpy())
        kw = dict(device=I.device, dtype=I.dtype)
        V_real = torch.from_numpy(V_np).to(**kw)
        S_real = torch.from_numpy(S_np).to(**kw)
        base = torch.from_numpy(b_np).to(**kw)

        if (self.grad_mode == "detach" or not torch.is_grad_enabled()
                or not I2.requires_grad):
            V, S = V_real, S_real
        elif self.grad_mode == "surrogate":
            V, S = _StraightThrough.apply(I2, V_real), S_real
        else:
            V_tw, r_tw = self.twin(I2, base)
            V = _StraightThrough.apply(V_tw, V_real)
            S = _StraightThrough.apply(r_tw, S_real)

        if squeeze:
            return ClampOut(V.squeeze(1), S.squeeze(1), base.squeeze(0))
        return ClampOut(V, S, base)

    def close(self):
        global _active_layer
        if self._closed:
            return
        try:
            self._ni.clean_up()
        finally:
            self._closed = True
            if _active_layer is self:
                _active_layer = None

    def __del__(self):
        try:
            self.close()
        except Exception:
            pass


__all__ = ["NiDAQClampLayer", "ClampOut", "detect_spikes"]
