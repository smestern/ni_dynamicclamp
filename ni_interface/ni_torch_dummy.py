"""No-DAQ stub for ``ni_torch``: a spiking LIF cell in pure Python/numpy.

Mirrors the public API of ``ni_torch`` so unit tests, CI machines and
offline training can run without the NI card. Units match the real
backend: current in **pA** in, **membrane volts** out.

The cell is a leaky integrate-and-fire neuron with a visible spike
(one step at ``vpeak``), a reset and an absolute refractory period.
Defaults are a plausible small cortical cell, with rheobase about
(vth - EL) / R = 133 pA. Change them with :func:`set_cell`. Do **not**
rely on it for physiology.

Like the real rig there is exactly one cell, so successive calls see a
continuous membrane state. ``run_step_loop`` is a plain-float Python
loop, which is fast enough for training (about 1 us per step).

Use::

    from ni_interface import ni_torch_dummy as ni_torch
    ni_torch.init_ni(dt_ms=0.1)
    V, _ = ni_torch.run_step_loop(I_pA_array, dt_ms=0.1)
"""
import numpy as np


class NiTorchError(RuntimeError):
    pass


# LIF parameters in SI units. Edit with set_cell(); read with get_cell().
_CELL_DEFAULTS = dict(
    R=150e6,          # input resistance, ohm
    tau=20e-3,        # membrane time constant, s
    EL=-0.070,        # resting potential, V
    vth=-0.050,       # spike threshold, V
    vreset=-0.065,    # post-spike reset, V
    vpeak=0.020,      # value reported on the spike step, V
    t_ref=2e-3,       # absolute refractory period, s
    noise_sd=0.0,     # Gaussian noise added to the *reported* V, V
)
_cell = dict(_CELL_DEFAULTS)

_state = {
    "initialised": False,
    "dt_ms": None,
    "scale_in": None,
    "scale_out": None,
    "ai_chan": None,
    "ao_chan": None,
    "v": _CELL_DEFAULTS["EL"],
    "ref_left": 0,         # refractory steps remaining
    "last_I": 0.0,         # last current applied, pA (mirrors the held AO value)
    "rng": np.random.default_rng(0),
    # C-API parity only: the proxy-spike latch from interface.cpp. The
    # PyTorch layer never enables it (raw V + Python spike detection).
    "proxy_spike": False,
    "vthresh": 0.0,
    "vreset": 0.0,
    "last_spike": 0,
}


def set_cell(**params):
    """Override LIF parameters (SI units, keys as in ``get_cell()``)."""
    unknown = set(params) - set(_CELL_DEFAULTS)
    if unknown:
        raise KeyError(f"unknown cell parameter(s): {sorted(unknown)}")
    _cell.update({k: float(v) for k, v in params.items()})


def reset_cell():
    """Restore default LIF parameters and put the membrane at rest."""
    _cell.clear()
    _cell.update(_CELL_DEFAULTS)
    _state.update(v=_cell["EL"], ref_left=0, last_I=0.0)


def get_cell():
    return dict(_cell)


def last_current_pA():
    """Current most recently applied to the cell (the held 'AO' value)."""
    return _state["last_I"]


def init_ni(dt_ms, scalefactor_in=0.1, scalefactor_out=1 / 0.5,
            runtime=1.0, ai_chan="Dev1/ai0", ao_chan="Dev1/ao0", seed=0):
    if _state["initialised"]:
        raise NiTorchError("init_ni() already called; call clean_up() first.")
    _state.update(
        initialised=True,
        dt_ms=float(dt_ms),
        scale_in=float(scalefactor_in),
        scale_out=float(scalefactor_out),
        ai_chan=ai_chan,
        ao_chan=ao_chan,
        v=_cell["EL"],
        ref_left=0,
        last_I=0.0,
        last_spike=0,
        rng=np.random.default_rng(seed),
    )


def turn_on_proxy_spike(vthresh_mV=-30.0, vreset_mV=-70.0):
    """C-API parity only. Emulates interface.cpp's latch on the output."""
    _state["proxy_spike"] = True
    _state["vthresh"] = float(vthresh_mV) / 1000.0
    _state["vreset"] = float(vreset_mV) / 1000.0


def _simulate(I_pA, dt_s, spk_out=None):
    """Advance the cell over ``I_pA`` (iterable of floats). Returns a list of V."""
    c = _cell
    k = dt_s / c["tau"]
    drive = c["R"] * 1e-12                  # V per pA
    EL, vth, vres, vpk = c["EL"], c["vth"], c["vreset"], c["vpeak"]
    ref_steps = int(round(c["t_ref"] / dt_s))
    v = _state["v"]
    ref = _state["ref_left"]
    proxy = _state["proxy_spike"]
    pth, pres, last_spike = _state["vthresh"], _state["vreset"], _state["last_spike"]

    I_list = list(I_pA)
    n = len(I_list)
    out = [0.0] * n
    noise = (_state["rng"].normal(0.0, c["noise_sd"], n).tolist()
             if c["noise_sd"] > 0 else None)

    for i in range(n):
        if ref > 0:
            ref -= 1
            v = vres
            vo = v
        else:
            v += k * (EL - v + drive * I_list[i])
            if v >= vth:
                vo = vpk
                v = vres
                ref = ref_steps
            else:
                vo = v
        if noise is not None:
            vo += noise[i]
        if proxy:
            if vo > pth:
                if last_spike == 0:
                    last_spike = 1
                else:
                    vo = pres
            else:
                last_spike = 0
            if spk_out is not None:
                spk_out[i] = float(last_spike)
        out[i] = vo

    _state["v"] = v
    _state["ref_left"] = ref
    _state["last_spike"] = last_spike
    if n:
        _state["last_I"] = float(I_list[-1])
    return out


def step_clamp(t_s, I_pA):
    """Single step. ``I_pA`` in pA. Returns membrane V (volts)."""
    if not _state["initialised"]:
        raise NiTorchError("init_ni() must be called first.")
    return _simulate([float(I_pA)], _state["dt_ms"] / 1000.0)[0]


def run_step_loop(I, dt_ms, t0=0.0, return_spikes=False):
    """Drive the dummy cell with ``I`` (1-D, pA). Returns ``(V, spk)``.

    ``spk`` is the C-style latch flag when ``return_spikes`` is set (only
    meaningful after ``turn_on_proxy_spike``), else ``None``.
    """
    if not _state["initialised"]:
        raise NiTorchError("init_ni() must be called before run_step_loop().")
    I = np.asarray(I, dtype=np.float64)
    if I.ndim != 1:
        raise ValueError(f"I must be 1-D, got shape {I.shape}")
    spk = np.zeros_like(I) if return_spikes else None
    V = np.asarray(_simulate(I.tolist(), float(dt_ms) / 1000.0, spk),
                   dtype=np.float64)
    return V, spk


def clean_up():
    if not _state["initialised"]:
        return 0.0
    _state["initialised"] = False
    _state["proxy_spike"] = False
    return 0.0


def is_initialised():
    return _state["initialised"]


__all__ = [
    "NiTorchError",
    "init_ni",
    "turn_on_proxy_spike",
    "step_clamp",
    "run_step_loop",
    "clean_up",
    "is_initialised",
    "set_cell",
    "reset_cell",
    "get_cell",
    "last_current_pA",
]
