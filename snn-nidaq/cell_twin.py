"""Differentiable stand-in for the clamped cell (physics-aware training).

The DAQ step can't be differentiated. In ``grad_mode="twin"`` the
:class:`~ni_torch_layer.NiDAQClampLayer` returns the **measured** V and
spikes in the forward pass, but routes the gradient through this model:

    V_out   = V_twin + (V_real   - V_twin).detach()
    spk_out = r_twin + (spk_real - r_twin).detach()

So the forward pass is exactly the cell, while the backward pass gets a
Jacobian with the right sign, gain and temporal smoothing.

Model (everything in pA, per batch column):

    I_f(t)   = exponential low-pass of I with time constant tau      (unit DC gain)
    I_s(t)   = the same with tau_spk (rate path; default tau_spk = tau)
    V_twin   = baseline + R * I_f                                    (passive RC)
    rate(Hz) = fI_slope * s * softrect((I_s - rheobase) / s)         (soft f-I curve)
    r_twin   = rate * dt                                             (expected spikes / step)

The spike path gets its own, faster filter. A real cell fires its first
spike 10-40 ms after a step, well before the membrane has charged
(tau_m ~ 30 ms on the rig), so filtering the rate with tau_m put the
twin's spikes too late and predicted about half the measured count. On
the 2026-12-11 rig trials a fitted tau_spk of 2-7 ms brought the
predicted/measured count ratio from 0.4-0.5 to ~1.05.
:func:`fit_spike_model` fits rheobase, slope and tau_spk to recorded
trials (calibrate_cell.py, and once per epoch in train_classifier.py).

``softrect(x) = (x + sqrt(x^2 + 1)) / 2`` is a smooth rectifier like
softplus, but its slope below rheobase decays as ``1 / (4 x^2)`` rather
than ``exp(x)``. With a spikes-only readout the spike rate is the only
gradient path, and a class driven 200 pA below rheobase got a softplus
slope of ~2e-9 (s = 10 pA): silent classes could never be pulled apart
(3 digits stuck at 2 of 3 classes). With softrect and s = 30 pA it is ~6e-3. Only the backward
pass uses the twin; the forward pass is always the measured cell.

Parameters are fixed buffers, set from a calibration JSON (see
``calibrate_cell.py``) or the defaults, which match ``ni_torch_dummy``.
They are non-persistent, so loading a classifier checkpoint never
overwrites the twin of the cell you are recording from.
"""
from __future__ import annotations

import math
from typing import Mapping, Optional, Sequence

import numpy as np
import torch
import torch.nn as nn


# Defaults match the ni_torch_dummy LIF (R=150 MOhm, tau=20 ms,
# rheobase=(vth-EL)/R=133 pA; f-I slope measured with calibrate_cell.py).
# soft_pA is the surrogate width of the spike gradient, not a measured
# property: 30 pA let spikes-only readouts separate silent classes (5 digits:
# 40% at 10 pA -> 58% at 30, 64% at 60; 3 digits break out by epoch 6).
# tau_spk_ms=None means "same as tau_ms".
DEFAULT_TWIN = dict(R_MOhm=150.0, tau_ms=20.0, rheobase_pA=133.0,
                    fI_slope_Hz_per_pA=0.4, soft_pA=30.0, tau_spk_ms=None)


class CellTwin(nn.Module):
    def __init__(self, dt_ms: float, *, R_MOhm: float = DEFAULT_TWIN["R_MOhm"],
                 tau_ms: float = DEFAULT_TWIN["tau_ms"],
                 rheobase_pA: float = DEFAULT_TWIN["rheobase_pA"],
                 fI_slope_Hz_per_pA: float = DEFAULT_TWIN["fI_slope_Hz_per_pA"],
                 soft_pA: float = DEFAULT_TWIN["soft_pA"],
                 tau_spk_ms: Optional[float] = DEFAULT_TWIN["tau_spk_ms"]):
        super().__init__()
        self.dt_ms = float(dt_ms)
        self.params: dict = {}
        self._kernel_cache: dict = {}
        self.set_params(R_MOhm=R_MOhm, tau_ms=tau_ms, rheobase_pA=rheobase_pA,
                        fI_slope_Hz_per_pA=fI_slope_Hz_per_pA, soft_pA=soft_pA,
                        tau_spk_ms=tau_spk_ms)

    @classmethod
    def from_cell(cls, dt_ms: float, cell: Optional[Mapping] = None) -> "CellTwin":
        """Build from a calibration dict (keys as in ``DEFAULT_TWIN``; extras ignored)."""
        kw = dict(DEFAULT_TWIN)
        if cell:
            kw.update({k: float(cell[k]) for k in DEFAULT_TWIN if cell.get(k) is not None})
        return cls(dt_ms, **kw)

    def set_params(self, **kw):
        """Update twin parameters (keys as in ``DEFAULT_TWIN``), e.g. after a refit."""
        unknown = set(kw) - set(DEFAULT_TWIN)
        if unknown:
            raise KeyError(f"unknown twin parameter(s): {sorted(unknown)}")
        p = dict(self.params)
        p.update({k: (None if v is None else float(v)) for k, v in kw.items()})
        for k in ("R_MOhm", "tau_ms", "soft_pA"):
            if p[k] is None or p[k] <= 0:
                raise ValueError("tau_ms, R_MOhm and soft_pA must be positive")
        if p.get("tau_spk_ms") is not None and p["tau_spk_ms"] <= 0:
            raise ValueError("tau_spk_ms must be positive")
        self.params = p
        self._kernel_cache.clear()

    @property
    def tau_spk_ms(self) -> float:
        """Rate-path filter time constant (``tau_ms`` unless set)."""
        t = self.params.get("tau_spk_ms")
        return self.params["tau_ms"] if t is None else t

    def extra_repr(self) -> str:
        return ", ".join(f"{k}={v:g}" for k, v in self.params.items() if v is not None)

    # ---- internals ----

    def _kernel_fft(self, tau_ms: float, n_fft: int, T: int, dtype, device) -> torch.Tensor:
        key = (tau_ms, n_fft, T, dtype, device)
        if key not in self._kernel_cache:
            h = exp_kernel(torch.tensor(tau_ms, dtype=torch.float64), self.dt_ms, T)
            self._kernel_cache[key] = torch.fft.rfft(
                h.to(device=device, dtype=dtype), n=n_fft)
        return self._kernel_cache[key]

    def filter(self, I: torch.Tensor, tau_ms: Optional[float] = None) -> torch.Tensor:
        """Causal exponential low-pass along dim 0 of ``(T, B)``, unit DC gain.
        ``tau_ms`` defaults to the membrane time constant."""
        tau_ms = self.params["tau_ms"] if tau_ms is None else float(tau_ms)
        T = I.shape[0]
        n_fft = 1 << (2 * T - 1).bit_length()
        H = self._kernel_fft(tau_ms, n_fft, T, I.dtype, I.device)
        Y = torch.fft.rfft(I, n=n_fft, dim=0) * H.unsqueeze(-1)
        return torch.fft.irfft(Y, n=n_fft, dim=0)[:T]

    # ---- forward ----

    def forward(self, I: torch.Tensor, baseline_V: torch.Tensor):
        """``I`` (T, B) pA, ``baseline_V`` (B,) volts -> ``(V_twin, r_twin)``, both (T, B)."""
        p = self.params
        I_f = self.filter(I)
        V = baseline_V.unsqueeze(0) + I_f * (p["R_MOhm"] * 1e-6)   # MOhm * pA = uV
        I_s = I_f if self.tau_spk_ms == p["tau_ms"] else self.filter(I, self.tau_spk_ms)
        rate = soft_rate(I_s, p["rheobase_pA"], p["fI_slope_Hz_per_pA"], p["soft_pA"])
        return V, rate * (self.dt_ms * 1e-3)


class RearmingTwin(CellTwin):
    """Twin of a cell that must be let go before it can spike again.

    ``CellTwin`` says that more current always gives more spikes. Cell B of
    2026-12-17 did the opposite: at 200 pA it fired 2 spikes in 200 ms when the
    current was steady, and 7 when it paused for 10 ms after every 20 ms. Here
    the cell is armed or not. Armed, it fires at a rate that rises with the
    current; a spike disarms it; it re-arms at a rate that *falls* with the
    current. ``h`` is the probability of being armed, in 1 ms steps::

        fired = h * (1 - exp(-lam(I)));   h += (1 - h) * (1 - exp(-rec(I))) - fired

    ``rearm``: tau_ms, threshold_pA, gain_Hz_per_pA (firing), rearm_max_Hz,
    rearm_half_pA, rearm_tau_ms, rearm_width_pA (recovery), soft_pA (surrogate
    width; wider than the fit, so that silent trials keep a gradient). They come
    from ``calibrate_pulses.py`` (:func:`fit_rearm`) and stay fixed during a run.
    """

    def __init__(self, dt_ms: float, *, rearm: Mapping, **kw):
        super().__init__(dt_ms, **kw)
        self.rearm = {k: float(v) for k, v in rearm.items() if isinstance(v, (int, float))}
        n = round(1.0 / self.dt_ms)
        if n < 1 or abs(n * self.dt_ms - 1.0) > 1e-6:
            raise ValueError("dt_ms must divide 1 ms")
        self._n = n

    def forward(self, I: torch.Tensor, baseline_V: torch.Tensor):
        V, _ = super().forward(I, baseline_V)
        n, (T, B) = self._n, I.shape
        if T % n:
            raise ValueError("the trial must be a whole number of ms")
        f = rearm_spikes(I.reshape(T // n, n, B).mean(1), self.rearm)
        return V, f.repeat_interleave(n, 0) / n


def rearm_spikes(I_ms: torch.Tensor, p: Mapping) -> torch.Tensor:
    """Expected spikes per ms, ``(T, B)``, for a current in 1 ms steps. ``p`` as
    in :class:`RearmingTwin`, floats or 0-d tensors (then differentiable)."""
    x, y = (_lowpass(I_ms, torch.as_tensor(p[k], dtype=I_ms.dtype), 1.0)
            for k in ("tau_ms", "rearm_tau_ms"))
    lam = soft_rate(x, p["threshold_pA"], p["gain_Hz_per_pA"], p["soft_pA"]) * 1e-3
    rec = p["rearm_max_Hz"] * torch.sigmoid((p["rearm_half_pA"] - y) / p["rearm_width_pA"]) * 1e-3
    fire, back = 1 - torch.exp(-lam), 1 - torch.exp(-rec)
    h, out = torch.ones_like(I_ms[0]), []
    for t in range(I_ms.shape[0]):
        f = h * fire[t]
        h = h - f + (1 - h) * back[t]
        out.append(f)
    return torch.stack(out)


REARM_KEYS = ("tau_ms", "threshold_pA", "gain_Hz_per_pA", "rearm_max_Hz", "rearm_half_pA",
              "rearm_tau_ms", "rearm_width_pA")


def fit_rearm(I_ms, counts, rheobase_pA: float, *, bin_ms: int = 10, steps: int = 250,
              lr: float = 0.05, soft_pA: float = 10.0) -> dict:
    """Fit :func:`rearm_spikes` to recorded trials by Poisson likelihood.
    ``I_ms`` (T, N) pA in 1 ms steps, ``counts`` (N, T / bin_ms) spikes."""
    I = torch.as_tensor(np.asarray(I_ms), dtype=torch.float64)
    C = torch.as_tensor(np.asarray(counts), dtype=torch.float64)
    r = float(rheobase_pA)
    start = torch.tensor([math.log(5.0), 1.25 * r, math.log(3.0), math.log(80.0), r,
                          math.log(7.0), math.log(25.0)], dtype=torch.float64)
    scale = torch.tensor([1.0, 20.0, 1.0, 1.0, 20.0, 1.0, 1.0], dtype=torch.float64)

    def unpack(z):
        u = start + scale * z
        v = [u[i] if k in ("threshold_pA", "rearm_half_pA") else torch.exp(u[i])
             for i, k in enumerate(REARM_KEYS)]
        return dict(zip(REARM_KEYS, v), soft_pA=soft_pA)

    with torch.enable_grad():
        z = torch.zeros(7, dtype=torch.float64, requires_grad=True)
        opt = torch.optim.Adam([z], lr=lr)
        for _ in range(steps):
            opt.zero_grad()
            pred = bin_sum(rearm_spikes(I, unpack(z)), bin_ms) + 1e-6
            (pred - C * torch.log(pred)).mean().backward()
            opt.step()
    return {k: float(v) for k, v in unpack(z.detach()).items()}


def bin_sum(x: torch.Tensor, bin_ms: int) -> torch.Tensor:
    """``(T, N)`` per ms -> ``(N, T / bin_ms)`` per bin."""
    return x.reshape(x.shape[0] // bin_ms, bin_ms, -1).sum(1).T


def softrect(x: torch.Tensor) -> torch.Tensor:
    """Smooth rectifier ``(x + sqrt(x^2 + 1)) / 2`` with algebraic (not
    exponential) tails, so the slope below threshold never vanishes."""
    return 0.5 * (x + torch.sqrt(x * x + 1.0))


def soft_rate(I_s, rheobase_pA, slope_Hz_per_pA, soft_pA):
    """Soft f-I curve in Hz: ``slope * s * softrect((I_s - rheobase) / s)``."""
    return slope_Hz_per_pA * soft_pA * softrect((I_s - rheobase_pA) / soft_pA)


def exp_kernel(tau_ms: torch.Tensor, dt_ms: float, T: int) -> torch.Tensor:
    """Causal exponential kernel ``(1 - a) a^j``, ``a = exp(-dt / tau)``, unit DC
    gain. Differentiable in ``tau_ms``."""
    a = torch.exp(-dt_ms / tau_ms)
    j = torch.arange(T, dtype=tau_ms.dtype, device=tau_ms.device)
    return (1.0 - a) * torch.exp(j * torch.log(a))


def _lowpass(I: torch.Tensor, tau_ms: torch.Tensor, dt_ms: float) -> torch.Tensor:
    T = I.shape[0]
    n_fft = 1 << (2 * T - 1).bit_length()
    H = torch.fft.rfft(exp_kernel(tau_ms, dt_ms, T), n=n_fft)
    return torch.fft.irfft(torch.fft.rfft(I, n=n_fft, dim=0) * H.unsqueeze(-1),
                           n=n_fft, dim=0)[:T]


FIT_KEYS = ("rheobase_pA", "fI_slope_Hz_per_pA", "tau_spk_ms")


def fit_spike_model(I, counts, dt_ms: float, params: Mapping, *,
                    fit: Sequence[str] = FIT_KEYS, steps: int = 300, lr: float = 0.05,
                    min_trials: int = 30, min_spikes: int = 20,
                    max_trials: int = 1500, seed: int = 0):
    """Fit the twin's spike path to recorded trials by Poisson likelihood.

    Parameters
    ----------
    I : (T, N) array/tensor of pA
        Current of each trial (any time step ``dt_ms``).
    counts : (N, K) array/tensor
        Measured spike counts in K equal time bins (``T`` is cut to a
        multiple of K, as in the classifier's readout).
    params : mapping
        Current twin parameters (``CellTwin.params``); the fit starts there.
        ``soft_pA`` is held fixed: it is the surrogate width, and fitting it
        would make it as sharp as the data allow, killing the gradient for
        silent classes.
    fit : keys to fit, from ``FIT_KEYS``. The rest are held at ``params``.

    Returns ``(new_params, info)``, or ``(None, info)`` if the data are too
    thin or the fit does not lower the likelihood. Bounds: rheobase in
    [0, max(2 * start, 50)] pA, slope in [0.02, 2] Hz/pA, tau_spk in
    [0.5, 50] ms.
    """
    I = torch.as_tensor(np.asarray(I), dtype=torch.float64)
    C = torch.as_tensor(np.asarray(counts), dtype=torch.float64)
    T, N = I.shape
    K = C.shape[1]
    info = dict(n_trials=int(N), n_spikes=int(C.sum().item()))
    if N < min_trials or info["n_spikes"] < min_spikes:
        info["skipped"] = "too few trials or spikes"
        return None, info
    if N > max_trials:                       # keep the fit cheap; most recent trials
        I, C, N = I[:, -max_trials:], C[-max_trials:], max_trials
    Tk = (T // K) * K
    p0 = dict(params)
    s = float(p0["soft_pA"])
    rheo0 = float(p0["rheobase_pA"])
    tau0 = float(p0.get("tau_spk_ms") or p0["tau_ms"])
    lo_hi = dict(rheobase_pA=(0.0, max(2 * rheo0, 50.0)),
                 fI_slope_Hz_per_pA=(0.02, 2.0), tau_spk_ms=(0.5, 50.0))

    # Unconstrained coordinates: rheobase in units of soft_pA, log slope, log tau.
    u = torch.zeros(3, dtype=torch.float64)
    base = torch.tensor([rheo0, math.log(float(p0["fI_slope_Hz_per_pA"])), math.log(tau0)],
                        dtype=torch.float64)
    mask = torch.tensor([k in fit for k in FIT_KEYS], dtype=torch.float64)

    def unpack(u):
        v = base + mask * u * torch.tensor([s, 1.0, 1.0], dtype=torch.float64)
        return v[0], torch.exp(v[1]), torch.exp(v[2])

    def nll(u):
        rheo, slope, tau = unpack(u)
        r = soft_rate(_lowpass(I, tau, dt_ms), rheo, slope, s) * (dt_ms * 1e-3)
        pred = r[:Tk].reshape(K, Tk // K, N).sum(1).T + 1e-9      # (N, K)
        return (pred - C * torch.log(pred)).mean()

    with torch.enable_grad():
        nll0 = float(nll(u))
        u.requires_grad_(True)
        opt = torch.optim.Adam([u], lr=lr)
        for _ in range(steps):
            opt.zero_grad()
            loss = nll(u)
            loss.backward()
            opt.step()
    with torch.no_grad():
        rheo, slope, tau = unpack(u.detach())
        new = dict(p0)
        vals = dict(rheobase_pA=float(rheo), fI_slope_Hz_per_pA=float(slope),
                    tau_spk_ms=float(tau))
        for k in fit:
            lo, hi = lo_hi[k]
            new[k] = min(max(vals[k], lo), hi)
        # Evaluate the clamped parameters.
        uc = torch.tensor([(new["rheobase_pA"] - rheo0) / s,
                           math.log(new["fI_slope_Hz_per_pA"] / float(p0["fI_slope_Hz_per_pA"])),
                           math.log(float(new.get("tau_spk_ms") or tau0) / tau0)],
                          dtype=torch.float64)
        nll1 = float(nll(uc))
    info.update(nll_before=nll0, nll_after=nll1)
    if not nll1 < nll0:
        info["skipped"] = "fit did not improve the likelihood"
        return None, info
    rheo, slope, tau = unpack(uc)
    with torch.no_grad():
        r = soft_rate(_lowpass(I, tau, dt_ms), rheo, slope, s) * (dt_ms * 1e-3)
        info["count_ratio"] = float(r[:Tk].sum() / max(C.sum().item(), 1e-9))
    return new, info


__all__ = ["CellTwin", "DEFAULT_TWIN", "softrect", "soft_rate", "exp_kernel",
           "fit_spike_model", "FIT_KEYS"]
