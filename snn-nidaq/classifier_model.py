"""Model and data utilities for the DAQ-in-the-loop MNIST classifier.

    image (784)
      -> rate-encode to (T_enc, B, 784) spikes          (encoder step enc_dt_ms, default 1 ms)
      -> Linear(784, H) -> snn.Synaptic LIF (fixed decays)
      -> Linear(H, 1) -> bias_pA + gain_pA * z -> max_abs_pA * tanh(. / max_abs_pA)
      -> zero-order hold up to the DAQ dt                (T = num_steps, e.g. 1000 x 0.1 ms)
      -> NiDAQClampLayer (real or dummy cell)            -> raw V, spike onsets, baseline
      -> K time bins of log1p(spike count)               (readout="spikes", default)
         [+ mean(V - baseline)/10 mV per bin              (readout="both")]
      -> Linear(K or 2K, 32) -> ReLU -> Linear(32, C)

Design notes (each one fixes a failure seen in earlier versions):

* Features use **fixed physical scaling**. A LayerNorm across
  heterogeneous stats (V in volts next to spike counts in the hundreds)
  mapped every sample to the same vector once any spikes occurred.
* No BatchNorm on the bottleneck. With batch_size=1 on the rig it
  removed each sample's mean current (the class code), and running
  stats made eval differ from train.
* Encoder decays are fixed by default. Learnable betas drifted to >= 1
  (snntorch clamps them to 1 with zero gradient), so the encoder became
  an integrator and I(t) turned into an unbounded time ramp.
* The encoder runs at a coarser dt than the DAQ; the cell low-pass
  filters the current anyway, and it is 10x cheaper.
* The default readout sees only the cell's **spikes**, as a neuron in a
  network would. With the membrane potential in the readout too
  (``readout="both"``, the pre-2026-12-11 behaviour), 3 digits stayed at
  97-100% through a dying cell that spiked in only 9-50% of trials per
  epoch: subthreshold DC levels alone carry the classes.
* Train with :meth:`SNN_DAQ_Classifier.rail_loss` on the pre-tanh drive.
  Without it, classes get pushed deep into the tanh rail, where
  tanh' ~ 1e-3 cuts the gradient to the encoder; classes that share a
  rail then cannot be pulled apart (7 and 9 merged on 5 digits).
"""
from __future__ import annotations

import math
import os
from typing import Optional, Sequence, Tuple

import numpy as np
import torch
import torch.nn as nn

import snntorch as snn
from snntorch import spikegen


DEFAULT_MNIST_ROOT = os.path.abspath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), os.pardir, "data", "mnist"))


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------

def make_mnist_subset(
    digits: Sequence[int] = (0, 1, 7),
    n_per_class_train: int = 400,
    n_per_class_test: int = 100,
    batch_size: int = 16,
    root: str = DEFAULT_MNIST_ROOT,
    seed: int = 0,
) -> Tuple[torch.utils.data.DataLoader, torch.utils.data.DataLoader, Tuple[int, ...]]:
    """Return train/test DataLoaders restricted to ``digits``.

    Labels are remapped to ``0..len(digits)-1``.
    """
    from torchvision import datasets, transforms

    tfm = transforms.ToTensor()      # (1, 28, 28) in [0, 1], used as spike prob
    train = datasets.MNIST(root=root, train=True, download=True, transform=tfm)
    test = datasets.MNIST(root=root, train=False, download=True, transform=tfm)

    digits = tuple(digits)
    remap = {d: i for i, d in enumerate(digits)}

    def _subset(ds, n_per_class):
        rng = np.random.default_rng(seed)
        targets = ds.targets.numpy() if hasattr(ds.targets, "numpy") else np.asarray(ds.targets)
        keep_idx = []
        for d in digits:
            idx = np.where(targets == d)[0]
            rng.shuffle(idx)
            keep_idx.extend(idx[:n_per_class].tolist())
        rng.shuffle(keep_idx)

        class _Remapped(torch.utils.data.Dataset):
            def __len__(self_inner):
                return len(keep_idx)

            def __getitem__(self_inner, i):
                x, y = ds[keep_idx[i]]
                return x.view(-1), remap[int(y)]

        return _Remapped()

    train_loader = torch.utils.data.DataLoader(
        _subset(train, n_per_class_train), batch_size=batch_size, shuffle=True)
    test_loader = torch.utils.data.DataLoader(
        _subset(test, n_per_class_test), batch_size=batch_size, shuffle=False)
    return train_loader, test_loader, digits


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------

READOUTS = ("spikes", "both", "voltage")


class SNN_DAQ_Classifier(nn.Module):
    """Encoder SNN -> 1-channel current bottleneck -> cell -> binned readout.

    Parameters
    ----------
    daq : NiDAQClampLayer
        Pre-built layer (real or dummy). The caller owns ``daq.close()``.
        Use ``grad_mode="twin"`` for end-to-end training.
    num_steps : int
        DAQ steps per sample (``num_steps * daq.dt_ms`` ms of cell time).
    enc_dt_ms : float
        Encoder time step. Must be an integer multiple of ``daq.dt_ms``
        that divides ``num_steps``.
    n_bins : int
        Number of time bins in the readout.
    readout : {"spikes", "both", "voltage"}
        Per-bin features: spike counts only (default), spike counts and mean
        V above baseline, or V only (an ablation).
    bias_pA, gain_pA : float
        Bottleneck operating point: ``I = bias_pA + gain_pA * z`` before the
        tanh limit. Fixed and not saved in the state_dict. Set the bias to
        the cell's rheobase so classes can land on either side of it.
    max_abs_pA : float
        Hard tanh limit on the current, a safety rail for the cell. Fixed and
        not saved in the state_dict (the run config records it).
    neg_abs_pA : float, optional
        Separate (smaller) limit for hyperpolarizing current. A silent class
        needs only a little negative current, while the spiking classes need
        the full positive range; on a high-R cell a symmetric rail slams the
        membrane far down. Default: ``max_abs_pA`` (symmetric).
    tau_syn_ms, tau_mem_ms : float
        Encoder synaptic and membrane time constants.
    learn_decay : bool
        Learn the encoder decays. Call :meth:`project_` after each
        optimizer step to keep them below 1.
    """

    def __init__(
        self,
        daq,
        *,
        num_inputs: int = 28 * 28,
        num_hidden: int = 64,
        num_classes: int = 3,
        num_steps: int = 1000,
        enc_dt_ms: float = 1.0,
        n_bins: int = 10,
        bias_pA: float = 133.0,
        gain_pA: float = 50.0,
        max_abs_pA: float = 500.0,
        tau_syn_ms: float = 5.0,
        tau_mem_ms: float = 10.0,
        learn_decay: bool = False,
        readout: str = "spikes",
        neg_abs_pA: Optional[float] = None,
    ):
        super().__init__()
        self.daq = daq
        ratio = enc_dt_ms / daq.dt_ms
        if ratio < 1 or abs(ratio - round(ratio)) > 1e-6:
            raise ValueError(f"enc_dt_ms={enc_dt_ms} must be an integer multiple "
                             f"of the DAQ dt ({daq.dt_ms} ms)")
        self.ratio = int(round(ratio))
        if num_steps % self.ratio:
            raise ValueError(f"num_steps={num_steps} must be divisible by "
                             f"enc_dt_ms/dt_ms={self.ratio}")
        if n_bins < 1 or n_bins > num_steps:
            raise ValueError(f"n_bins={n_bins} must be in [1, num_steps]")
        if readout not in READOUTS:
            raise ValueError(f"readout={readout!r} must be one of {READOUTS}")
        self.readout = readout
        self.num_steps = num_steps
        self.T_enc = num_steps // self.ratio
        self.n_bins = n_bins
        self.num_classes = num_classes

        # Encoder
        self.fc1 = nn.Linear(num_inputs, num_hidden)
        self.lif1 = snn.Synaptic(
            alpha=math.exp(-enc_dt_ms / tau_syn_ms),
            beta=math.exp(-enc_dt_ms / tau_mem_ms),
            learn_alpha=learn_decay, learn_beta=learn_decay,
            reset_mechanism="zero", init_hidden=False,
        )
        self.learn_decay = learn_decay

        # Bottleneck (pA)
        self.fc_bn = nn.Linear(num_hidden, 1)
        # Operating point, not learned (fc_bn's weight and bias already learn
        # the offset and scale). Non-persistent, so a checkpoint loaded on a
        # different cell re-centres on *that* cell's rheobase.
        self.register_buffer("bias_pA", torch.tensor(float(bias_pA)), persistent=False)
        self.register_buffer("gain_pA", torch.tensor(float(gain_pA)), persistent=False)
        # Not persistent: a checkpoint must never override the rail passed in
        # (--max-abs-pA beats the checkpoint's config; see common.load_checkpoint).
        self.register_buffer("max_abs_pA", torch.tensor(float(max_abs_pA)), persistent=False)
        self.register_buffer("neg_abs_pA", torch.tensor(float(
            max_abs_pA if neg_abs_pA is None else neg_abs_pA)), persistent=False)

        # Readout
        n_feat = n_bins * (2 if readout == "both" else 1)
        self.head = nn.Sequential(
            nn.Linear(n_feat, 32),
            nn.ReLU(),
            nn.Linear(32, num_classes),
        )

    # ---------- pieces ----------

    @torch.no_grad()
    def project_(self):
        """Keep learnable encoder decays inside (0, 0.999)."""
        if self.learn_decay:
            self.lif1.alpha.clamp_(0.0, 0.999)
            self.lif1.beta.clamp_(0.0, 0.999)

    def drive(self, x: torch.Tensor) -> torch.Tensor:
        """Flattened images ``(B, 784)`` -> pre-rail drive ``(T_enc, B)`` in pA."""
        spk_in = spikegen.rate(x, num_steps=self.T_enc)     # (T_enc, B, 784)
        cur = self.fc1(spk_in)                              # one batched matmul
        syn, mem = self.lif1.reset_mem()
        mems = []
        for t in range(self.T_enc):
            _, syn, mem = self.lif1(cur[t], syn, mem)
            mems.append(mem)
        z = self.fc_bn(torch.stack(mems)).squeeze(-1)       # (T_enc, B)
        return self.bias_pA + self.gain_pA * z

    def squash(self, drive: torch.Tensor) -> torch.Tensor:
        """Drive ``(T_enc, B)`` -> current ``(T, B)`` in pA: tanh rail, then
        zero-order hold up to the DAQ step."""
        hi, lo = self.max_abs_pA, self.neg_abs_pA
        I = torch.where(drive >= 0, hi * torch.tanh(drive / hi), lo * torch.tanh(drive / lo))
        return I.repeat_interleave(self.ratio, dim=0)

    def current(self, x: torch.Tensor) -> torch.Tensor:
        """Flattened images ``(B, 784)`` -> bottleneck current ``(T, B)`` in pA."""
        return self.squash(self.drive(x))

    def rail_loss(self, drive: torch.Tensor) -> torch.Tensor:
        """``mean(relu(|drive| / max_abs_pA - 1)^2)``.

        Zero while the drive stays inside the tanh knee (``|I| <= 0.76 *
        max_abs_pA``), so the full range is still usable; it only grows
        once the drive goes past the point where the rail kills the
        gradient.
        """
        return (drive.abs() / self.max_abs_pA - 1).clamp_min(0).pow(2).mean()

    def features(self, out) -> torch.Tensor:
        """``ClampOut`` with (T, B) traces -> features ``(B, K)`` (``(B, 2K)``
        for ``readout="both"``: V bins first, then spike bins)."""
        V, spikes, baseline = out
        T, B = V.shape
        K = self.n_bins
        Tk = (T // K) * K
        parts = []
        if self.readout in ("voltage", "both"):
            dv = (V[:Tk] - baseline.unsqueeze(0)) * 1e3 / 10.0  # 10 mV units
            parts.append(dv.reshape(K, Tk // K, B).mean(dim=1))
        if self.readout in ("spikes", "both"):
            parts.append(torch.log1p(spikes[:Tk].reshape(K, Tk // K, B).sum(dim=1)))
        return torch.cat(parts, dim=0).T

    # ---------- forward ----------

    def forward(self, x: torch.Tensor, return_trace: bool = False):
        if x.dim() == 3:
            x = x.view(x.shape[0], -1)
        drive = self.drive(x)
        I = self.squash(drive)
        out = self.daq(I)
        feats = self.features(out)
        logits = self.head(feats)
        if return_trace:
            return logits, dict(I=I, V=out.V, spikes=out.spikes,
                                baseline=out.baseline, feats=feats, drive=drive)
        return logits


def evaluate(model: SNN_DAQ_Classifier, loader, record=None) -> float:
    """Top-1 accuracy of ``model`` over ``loader``.

    ``record(x, y, logits, trace)``, if given, is called for every batch with
    the forward trace (e.g. :meth:`common.TraceRecorder.hook`).
    """
    was_training = model.training
    model.eval()
    correct = total = 0
    with torch.no_grad():
        for x, y in loader:
            if record is None:
                logits = model(x)
            else:
                logits, tr = model(x, return_trace=True)
                record(x, y, logits, tr)
            correct += (logits.argmax(dim=1) == y).sum().item()
            total += y.numel()
    model.train(was_training)
    return correct / max(total, 1)


__all__ = ["DEFAULT_MNIST_ROOT", "make_mnist_subset", "SNN_DAQ_Classifier", "evaluate",
           "READOUTS"]
