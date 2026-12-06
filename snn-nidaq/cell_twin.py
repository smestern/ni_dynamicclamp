"""Differentiable stand-in for the clamped cell (physics-aware training).

The DAQ step can't be differentiated. In ``grad_mode="twin"`` the
:class:`~ni_torch_layer.NiDAQClampLayer` returns the **measured** V and
spikes in the forward pass, but routes the gradient through this model:

    V_out   = V_twin + (V_real   - V_twin).detach()
    spk_out = r_twin + (spk_real - r_twin).detach()

So the forward pass is exactly the cell, while the backward pass gets a
Jacobian with the right sign, gain and temporal smoothing.

Model (everything in pA, per batch column):

    I_f(t)   = exponential low-pass of I with time constant tau  (unit DC gain)
    V_twin   = baseline + R * I_f                                (passive RC)
    rate(Hz) = fI_slope * s * softplus((I_f - rheobase) / s)     (soft f-I curve)
    r_twin   = rate * dt                                         (expected spikes / step)

Parameters are fixed buffers, set from a calibration JSON (see
``calibrate_cell.py``) or the defaults, which match ``ni_torch_dummy``.
They are non-persistent, so loading a classifier checkpoint never
overwrites the twin of the cell you are recording from.
"""
from __future__ import annotations

import math
from typing import Mapping, Optional

import torch
import torch.nn as nn
import torch.nn.functional as F


# Defaults match the ni_torch_dummy LIF (R=150 MOhm, tau=20 ms,
# rheobase=(vth-EL)/R=133 pA; f-I slope measured with calibrate_cell.py).
DEFAULT_TWIN = dict(R_MOhm=150.0, tau_ms=20.0, rheobase_pA=133.0,
                    fI_slope_Hz_per_pA=0.4, soft_pA=10.0)


class CellTwin(nn.Module):
    def __init__(self, dt_ms: float, *, R_MOhm: float = DEFAULT_TWIN["R_MOhm"],
                 tau_ms: float = DEFAULT_TWIN["tau_ms"],
                 rheobase_pA: float = DEFAULT_TWIN["rheobase_pA"],
                 fI_slope_Hz_per_pA: float = DEFAULT_TWIN["fI_slope_Hz_per_pA"],
                 soft_pA: float = DEFAULT_TWIN["soft_pA"]):
        super().__init__()
        if tau_ms <= 0 or R_MOhm <= 0 or soft_pA <= 0:
            raise ValueError("tau_ms, R_MOhm and soft_pA must be positive")
        self.dt_ms = float(dt_ms)
        self.params = dict(R_MOhm=float(R_MOhm), tau_ms=float(tau_ms),
                           rheobase_pA=float(rheobase_pA),
                           fI_slope_Hz_per_pA=float(fI_slope_Hz_per_pA),
                           soft_pA=float(soft_pA))
        self._kernel_cache: dict = {}

    @classmethod
    def from_cell(cls, dt_ms: float, cell: Optional[Mapping] = None) -> "CellTwin":
        """Build from a calibration dict (keys as in ``DEFAULT_TWIN``; extras ignored)."""
        kw = dict(DEFAULT_TWIN)
        if cell:
            kw.update({k: float(cell[k]) for k in DEFAULT_TWIN if cell.get(k) is not None})
        return cls(dt_ms, **kw)

    def extra_repr(self) -> str:
        return ", ".join(f"{k}={v:g}" for k, v in self.params.items())

    # ---- internals ----

    def _kernel_fft(self, n_fft: int, T: int, dtype, device) -> torch.Tensor:
        key = (n_fft, T, dtype, device)
        if key not in self._kernel_cache:
            a = math.exp(-self.dt_ms / self.params["tau_ms"])
            j = torch.arange(T, dtype=torch.float64)
            h = (1.0 - a) * torch.pow(torch.tensor(a, dtype=torch.float64), j)
            self._kernel_cache[key] = torch.fft.rfft(
                h.to(device=device, dtype=dtype), n=n_fft)
        return self._kernel_cache[key]

    def filter(self, I: torch.Tensor) -> torch.Tensor:
        """Causal exponential low-pass along dim 0 of ``(T, B)``, unit DC gain."""
        T = I.shape[0]
        n_fft = 1 << (2 * T - 1).bit_length()
        H = self._kernel_fft(n_fft, T, I.dtype, I.device)
        Y = torch.fft.rfft(I, n=n_fft, dim=0) * H.unsqueeze(-1)
        return torch.fft.irfft(Y, n=n_fft, dim=0)[:T]

    # ---- forward ----

    def forward(self, I: torch.Tensor, baseline_V: torch.Tensor):
        """``I`` (T, B) pA, ``baseline_V`` (B,) volts -> ``(V_twin, r_twin)``, both (T, B)."""
        p = self.params
        I_f = self.filter(I)
        V = baseline_V.unsqueeze(0) + I_f * (p["R_MOhm"] * 1e-6)   # MOhm * pA = uV
        s = p["soft_pA"]
        rate = p["fI_slope_Hz_per_pA"] * s * F.softplus((I_f - p["rheobase_pA"]) / s)
        return V, rate * (self.dt_ms * 1e-3)


__all__ = ["CellTwin", "DEFAULT_TWIN"]
