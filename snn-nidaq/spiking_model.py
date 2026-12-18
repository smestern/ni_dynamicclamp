"""Fully spiking classifier with one living neuron in the middle.

Every connection carries spikes::

    image (784)
      -> Poisson spikes, up to rate_hz per pixel          (1 ms steps)
      -> H LIF units, 80% excitatory / 20% inhibitory
      -> each unit spike adds a postsynaptic current       (pA, at the DAQ step)
      -> tanh rail -> the cell (NiDAQClampLayer)           -> spikes
      -> delayed synapses -> LIF layer -> C output LIF units
      -> answer = the output unit that fires the most

Differences from :class:`classifier_model.SNN_DAQ_Classifier`, which is
kept for the 2026-12-11 checkpoints:

* There the current was a weighted sum of the hidden units' *membrane
  voltages*; their spikes were never used. With input pixels firing at up
  to 1000 Hz, the units reset on every second step, and some digits
  reached the cell as a 500 Hz square wave. Here only spikes leave the
  units, and each one adds a current with a synaptic rise and decay.
* There is no holding current (``bias_pA`` was the cell's rheobase).
  All the drive is synaptic.
* A unit is excitatory or inhibitory for good, and its largest
  postsynaptic current is capped (``psc_max_pA``).
* The decoder is made of LIF units driven by the cell's spikes, not a ReLU
  layer on binned counts. On cell 2's recorded spike trains this costs
  about 2 points (3 digits 91% vs 93%, 5 digits 62% vs 64%).

:meth:`SpikingClassifier.tune_` scales a random network so that its units
fire at a normal rate and the cell gets enough current to spike. Without
it, some random networks never make the cell fire, which makes a
decoder-only control fail for a trivial reason.
"""
from __future__ import annotations

import math
from typing import Optional

import torch
import torch.nn as nn


class _Spike(torch.autograd.Function):
    """Heaviside step; arctan surrogate gradient."""

    @staticmethod
    def forward(ctx, x):
        ctx.save_for_backward(x)
        return (x > 0).to(x.dtype)

    @staticmethod
    def backward(ctx, grad):
        x, = ctx.saved_tensors
        return grad / (1.0 + (math.pi * x) ** 2)


spike = _Spike.apply


def psc_kernel(rise_ms: float, decay_ms: float, dt_ms: float, T: int) -> torch.Tensor:
    """Double-exponential postsynaptic current, peak 1, ``T`` samples."""
    if not 0 < rise_ms < decay_ms:
        raise ValueError("need 0 < rise_ms < decay_ms")
    t = torch.arange(T, dtype=torch.float64) * dt_ms
    k = torch.exp(-t / decay_ms) - torch.exp(-t / rise_ms)
    return (k / k.max()).to(torch.get_default_dtype())


def _causal_conv(x: torch.Tensor, kernel_fft: torch.Tensor, n_fft: int) -> torch.Tensor:
    """``x`` (T, B) filtered along time with a kernel given by its rfft."""
    Y = torch.fft.rfft(x, n=n_fft, dim=0) * kernel_fft.unsqueeze(-1)
    return torch.fft.irfft(Y, n=n_fft, dim=0)[:x.shape[0]]


class SpikingDecoder(nn.Module):
    """The cell's spike train -> delayed synapses -> LIF units -> C output LIF units.

    Input ``(B, T)``: spikes per 1 ms. Returns ``(B, C)``: spikes fired by each
    output unit, used as the logits. The last membrane voltage (x 0.01)
    breaks ties. The decoder keeps running for ``tail_ms`` after the
    stimulus, which costs no cell time. Some units are tonically active at
    the start, so that "no spikes from the cell" can be an answer too.
    """

    def __init__(self, num_classes: int, T_ms: int, *, hidden: int = 32,
                 n_delays: int = 10, delay_ms: int = 10, tail_ms: int = 40,
                 dt_ms: int = 2, tau_syn_ms: float = 10.0, tau_mem_ms: float = 20.0):
        super().__init__()
        if T_ms % dt_ms or delay_ms % dt_ms:
            raise ValueError("T_ms and delay_ms must be multiples of dt_ms")
        self.dt, self.T_ms = dt_ms, T_ms
        self.n_delays, self.d_steps = n_delays, delay_ms // dt_ms
        self.n_steps = (T_ms + tail_ms) // dt_ms
        self.a = math.exp(-dt_ms / tau_syn_ms)
        self.b = math.exp(-dt_ms / tau_mem_ms)
        self.fc1 = nn.Linear(n_delays, hidden)
        self.fc2 = nn.Linear(hidden, num_classes)
        with torch.no_grad():
            self.fc1.weight.normal_(0, 0.4)
            self.fc1.bias.uniform_(-0.1, 0.3)               # tonic input, per step
            self.fc2.weight.normal_(0, 0.9 / math.sqrt(hidden))
            self.fc2.bias.fill_(0.16)

    def forward(self, f: torch.Tensor) -> torch.Tensor:
        B = f.shape[0]
        x = f.reshape(B, self.T_ms // self.dt, self.dt).sum(-1).T       # (steps, B)
        x = torch.cat([x, x.new_zeros(self.n_steps, B)])
        lines = [torch.cat([x.new_zeros(k * self.d_steps, B), x])[:self.n_steps]
                 for k in range(self.n_delays)]
        drive = torch.stack(lines, -1) @ self.fc1.weight.T               # (steps, B, H)
        g = (1.0 - self.a) * self.dt
        i1 = m1 = drive.new_zeros(B, drive.shape[-1])
        i2 = m2 = total = drive.new_zeros(B, self.fc2.out_features)
        for t in range(self.n_steps):
            i1 = self.a * i1 + drive[t]
            m1 = self.b * m1 + g * i1 + self.fc1.bias
            o1 = spike(m1 - 1.0)
            m1 = m1 - o1
            i2 = self.a * i2 + o1 @ self.fc2.weight.T
            m2 = self.b * m2 + g * i2 + self.fc2.bias
            o2 = spike(m2 - 1.0)
            m2 = m2 - o2
            total = total + o2
        return total + 0.01 * torch.tanh(m2)


class SpikingClassifier(nn.Module):
    """Spiking encoder -> synaptic current -> cell -> spiking decoder.

    Parameters
    ----------
    daq : NiDAQClampLayer
        Real or dummy; the caller owns ``daq.close()``.
    num_steps : int
        DAQ steps per trial; must be a whole number of encoder steps.
    max_abs_pA, neg_abs_pA : float
        Hard limits on the current (tanh), the safety rails for the cell.
    rate_hz : float
        Firing rate of a fully white input pixel.
    psc_pA, psc_max_pA : float
        Peak postsynaptic current for a weight of 1, and the largest
        allowed for any unit (see :meth:`project_`).
    tau_e_ms, tau_i_ms : (rise, decay)
        Excitatory and inhibitory synaptic kinetics.
    rate_max_hz : float
        :meth:`rate_loss` penalises units that fire faster than this.
    unit_window_ms : int
        0 (default): a unit may fire for the whole trial. W > 0: each unit
        responds only in its own W ms, and the latencies of the excitatory and
        of the inhibitory units each tile the trial. A static image then gives a
        flat current at the start, but learning can shape it in time, with
        the lows made by inhibition. Units that respond throughout cannot do that.
    pulses, rhythm_ms : int, (on, off)
        0 (default): the current runs for the whole trial. N > 0: a rhythm
        shuts the current off for ``off`` ms before each of N pulses of ``on``
        ms, and the hidden units are split into N groups, one per pulse, so
        that each pulse can be strong or weak on its own. ``num_steps`` must be
        ``N * (on + off)`` ms. Cell B of 2026-12-17 fired at most ~4 shrinking
        spikes under steady current, but followed every 20 ms pulse of
        >= 150 pA with one full spike when the current stopped for 10 ms in
        between. Rates are then counted within a unit's own slot.
    """

    readout = "spikes"
    ENC_DT_MS = 1.0

    def __init__(self, daq, *, num_classes: int = 3, num_hidden: int = 64,
                 num_steps: int = 1000, max_abs_pA: float = 250.0,
                 neg_abs_pA: Optional[float] = None, rate_hz: float = 100.0,
                 psc_pA: float = 10.0, psc_max_pA: float = 60.0,
                 tau_e_ms=(0.5, 5.0), tau_i_ms=(1.0, 10.0), frac_exc: float = 0.8,
                 tau_syn_ms: float = 5.0, tau_mem_ms: float = 10.0,
                 refractory_ms: int = 2, rate_max_hz: float = 60.0,
                 decoder_hidden: int = 32, n_bins: int = 10, num_inputs: int = 28 * 28,
                 unit_window_ms: int = 0, pulses: int = 0, rhythm_ms=(20, 10)):
        super().__init__()
        ratio = self.ENC_DT_MS / daq.dt_ms
        if ratio < 1 or abs(ratio - round(ratio)) > 1e-6 or num_steps % int(round(ratio)):
            raise ValueError("the DAQ step must divide 1 ms, and num_steps must be a "
                             "whole number of ms")
        self.daq = daq
        self.ratio = int(round(ratio))
        self.num_steps, self.T_enc = num_steps, num_steps // self.ratio
        self.num_classes, self.n_bins = num_classes, n_bins
        self.rate_hz, self.rate_max_hz = float(rate_hz), float(rate_max_hz)
        self.psc_pA, self.psc_max_pA = float(psc_pA), float(psc_max_pA)
        self.refractory = int(refractory_ms)
        self.a = math.exp(-self.ENC_DT_MS / tau_syn_ms)
        self.b = math.exp(-self.ENC_DT_MS / tau_mem_ms)

        self.fc1 = nn.Linear(num_inputs, num_hidden)
        n_exc = int(round(frac_exc * num_hidden))
        self.register_buffer("exc", torch.arange(num_hidden) < n_exc)
        self.w = nn.Parameter(0.5 + torch.rand(num_hidden))     # |w| * psc_pA = peak PSC
        self.head = SpikingDecoder(num_classes, self.T_enc, hidden=decoder_hidden,
                                   n_delays=max(10, self.T_enc // 10))

        self.pulses = int(pulses)
        gate = slot = None
        if unit_window_ms and pulses:
            raise ValueError("use unit_window_ms or pulses, not both")
        if unit_window_ms:
            W, half = int(unit_window_ms), int(unit_window_ms) // 2
            lat = torch.zeros(num_hidden)
            for sel in (self.exc, ~self.exc):
                lat[sel] = torch.linspace(-half, self.T_enc - half - 1, int(sel.sum()))
            t = torch.arange(self.T_enc).unsqueeze(1)
            slot = ((t >= lat) & (t < lat + W)).to(torch.get_default_dtype())
        if self.pulses:
            on, off = (int(v) for v in rhythm_ms)
            if self.T_enc != self.pulses * (on + off):
                raise ValueError("num_steps must be pulses * (on + off) ms")
            t = torch.arange(self.T_enc)
            gate = (t % (on + off) >= off).float().repeat_interleave(self.ratio).unsqueeze(1)
            slot = (t // (on + off)).unsqueeze(1) == torch.arange(num_hidden) % self.pulses
            slot = slot.to(torch.get_default_dtype())
        self.register_buffer("gate", gate, persistent=False)    # (num_steps, 1): current on
        self.register_buffer("slot", slot, persistent=False)    # (T_enc, H): unit may fire

        # Not persistent: the rails and the kernels belong to this run.
        neg = max_abs_pA if neg_abs_pA is None else neg_abs_pA
        for name, v in (("max_abs_pA", max_abs_pA), ("neg_abs_pA", neg)):
            self.register_buffer(name, torch.tensor(float(v)), persistent=False)
        self._n_fft = 1 << (2 * num_steps - 1).bit_length()
        for name, (rise, decay) in (("kE", tau_e_ms), ("kI", tau_i_ms)):
            k = psc_kernel(rise, decay, daq.dt_ms, num_steps)
            self.register_buffer(name, torch.fft.rfft(k, n=self._n_fft), persistent=False)

    # ---------- encoder ----------

    def encode(self, x: torch.Tensor) -> torch.Tensor:
        """Images ``(B, 784)`` in [0, 1] -> unit spikes ``(T_enc, B, H)``."""
        p = (x * self.rate_hz * self.ENC_DT_MS * 1e-3).clamp(0, 1)
        cur = self.fc1(torch.bernoulli(p.expand(self.T_enc, *x.shape)))
        i = m = ref = cur.new_zeros(cur.shape[1:])
        out = []
        for t in range(self.T_enc):
            i = self.a * i + cur[t]
            m = (self.b * m + i) * (ref <= 0)
            if self.slot is not None:
                m = m * self.slot[t]                        # held at rest outside its slot
            o = spike(m - 1.0)
            fired = o.detach()
            m = m * (1.0 - fired)                           # reset to rest
            ref = (ref - 1.0).clamp_min(0) + fired * self.refractory
            out.append(o)
        return torch.stack(out)

    def synaptic_current(self, S: torch.Tensor):
        """Unit spikes -> ``(excitatory, inhibitory)`` current, both ``(T, B)``
        and >= 0, in pA at the DAQ step."""
        amp = self.w.abs() * self.psc_pA
        T, B, _ = S.shape
        out = []
        for sel, k in ((self.exc, self.kE), (~self.exc, self.kI)):
            x = S.new_zeros(T * self.ratio, B)
            x = x.index_copy(0, torch.arange(0, T * self.ratio, self.ratio),
                             S[..., sel] @ amp[sel])        # impulses at the spike times
            out.append(_causal_conv(x, k, self._n_fft))
        return out

    def drive(self, x: torch.Tensor):
        """Images -> ``(drive (T, B) in pA before the rails, unit spikes)``."""
        S = self.encode(x)
        E, I = self.synaptic_current(S)
        return E - I, S

    def squash(self, drive: torch.Tensor) -> torch.Tensor:
        hi, lo = self.max_abs_pA, self.neg_abs_pA
        I = torch.where(drive >= 0, hi * torch.tanh(drive / hi), lo * torch.tanh(drive / lo))
        return I if self.gate is None else I * self.gate

    def unit_rates(self, S: torch.Tensor) -> torch.Tensor:
        """Mean rate of each unit in Hz, within its own slot if it has one."""
        n = S.shape[0] if self.slot is None else self.slot.sum(0).clamp_min(1)
        return S.mean(1).sum(0) / n * 1000.0 / self.ENC_DT_MS

    # ---------- penalties and constraints ----------

    def rail_loss(self, drive: torch.Tensor) -> torch.Tensor:
        """Zero inside the knee of the rail, see ``SNN_DAQ_Classifier.rail_loss``."""
        return (drive.abs() / self.max_abs_pA - 1).clamp_min(0).pow(2).mean()

    def rate_loss(self, S: torch.Tensor) -> torch.Tensor:
        """Zero while every unit's mean rate is below ``rate_max_hz``."""
        hz = self.unit_rates(S)
        return ((hz / self.rate_max_hz - 1).clamp_min(0)).pow(2).mean()

    @torch.no_grad()
    def project_(self):
        """After each step: keep weights >= 0 and every PSC <= ``psc_max_pA``."""
        self.w.clamp_(0.0, self.psc_max_pA / self.psc_pA)

    @torch.no_grad()
    def tune_(self, x: torch.Tensor, *, net_pA: float, inh_pA: float = 40.0,
              unit_hz: float = 30.0, iters: int = 25) -> dict:
        """Scale a random network to a working starting point.

        Uses images only (no labels, no cell). Each unit's input is scaled
        until it fires near ``unit_hz`` averaged over ``x``; then the excitatory and
        inhibitory synapses are scaled so the mean current is ``net_pA``.
        Returns the resulting rates and currents.
        """
        for _ in range(iters):
            hz = self.unit_rates(self.encode(x))
            gain = ((unit_hz + 1.0) / (hz + 1.0)).pow(0.3).clamp(0.7, 1.4)
            self.fc1.weight.mul_(gain.unsqueeze(1))
            # A unit that mostly gets negative input cannot be fixed by scaling.
            self.fc1.bias.add_(0.004 * (hz < 0.2 * unit_hz))
        S = self.encode(x)
        skip = (torch.arange(self.num_steps) >= self.num_steps // 5 if self.gate is None
                else self.gate[:, 0] > 0)                   # after the onset / in the pulses
        E, I = self.synaptic_current(S)
        self.w[self.exc] *= (net_pA + inh_pA) / E[skip].mean().clamp_min(1e-3)
        self.w[~self.exc] *= inh_pA / I[skip].mean().clamp_min(1e-3)
        self.project_()
        E, I = self.synaptic_current(S)
        amp = self.w * self.psc_pA
        return dict(unit_hz=float(self.unit_rates(S).mean()), exc_pA=float(E[skip].mean()),
                    inh_pA=float(I[skip].mean()), psc_median_pA=float(amp.median()),
                    psc_max_pA=float(amp.max()))

    # ---------- forward ----------

    def features(self, out) -> torch.Tensor:
        """The cell's spikes per ms, ``(B, T_enc)``: the decoder's only input."""
        return out.spikes.reshape(self.T_enc, self.ratio, -1).sum(1).T

    def forward(self, x: torch.Tensor, return_trace: bool = False):
        x = x.reshape(x.shape[0], -1)
        drive, S = self.drive(x)
        I = self.squash(drive)
        out = self.daq(I)
        feats = self.features(out)
        logits = self.head(feats)
        if return_trace:
            return logits, dict(I=I, V=out.V, spikes=out.spikes, baseline=out.baseline,
                                feats=feats, drive=drive, unit_spikes=S)
        return logits


__all__ = ["SpikingClassifier", "SpikingDecoder", "psc_kernel", "spike"]
