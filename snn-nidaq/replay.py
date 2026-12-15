"""Make the most of every trial the cell gives: head replay and twin refits.

On the rig each training sample costs ~150 ms of a cell's limited life,
and at batch size 1 the readout head cannot keep up with the moving
encoder. On cell 2 (2026-12-11) a decoder trained offline read the class
from the recorded spikes at 97% while the network averaged 79%; a fresh
head fitted to the last 3 epochs of trials, at each epoch, got 93% (5 digits: 51% -> 59%).

:class:`TrialBuffer` keeps the most recent **training** trials (never
test trials) as

* the readout features the cell actually produced, plus the label, so
  :func:`replay_head` can train the head on them between cell trials at no
  cell time, and
* the current at encoder resolution and per-bin spike counts, so
  :func:`cell_twin.fit_spike_model` can refit the twin's spike path to the
  cell as it runs down, and :func:`count_report` can flag silent classes
  and depolarization block.
"""
from __future__ import annotations

from collections import deque
from typing import Optional, Sequence

import numpy as np
import torch
import torch.nn as nn


class TrialBuffer:
    """FIFO of the last ``capacity`` training trials."""

    def __init__(self, capacity: int):
        if capacity < 1:
            raise ValueError("capacity must be >= 1")
        self.capacity = int(capacity)
        self._feats: deque = deque(maxlen=self.capacity)
        self._label: deque = deque(maxlen=self.capacity)
        self._I: deque = deque(maxlen=self.capacity)
        self._counts: deque = deque(maxlen=self.capacity)

    def __len__(self) -> int:
        return len(self._label)

    @torch.no_grad()
    def add(self, feats: torch.Tensor, y: torch.Tensor, I_enc: torch.Tensor,
            counts: torch.Tensor):
        """``feats`` (B, F), ``y`` (B,), ``I_enc`` (T_enc, B) pA, ``counts`` (B, K)."""
        feats = feats.detach().float().cpu()
        y = y.detach().reshape(-1).cpu()
        I_enc = I_enc.detach().float().cpu()
        counts = counts.detach().float().cpu()
        for b in range(y.numel()):
            self._feats.append(feats[b])
            self._label.append(int(y[b]))
            self._I.append(I_enc[:, b])
            self._counts.append(counts[b])

    def sample(self, n: int, generator: Optional[torch.Generator] = None):
        """``n`` trials drawn with replacement -> ``(feats (n, F), labels (n,))``."""
        idx = torch.randint(len(self), (n,), generator=generator).tolist()
        return (torch.stack([self._feats[i] for i in idx]),
                torch.tensor([self._label[i] for i in idx], dtype=torch.long))

    def arrays(self):
        """All trials: ``I (T_enc, N)``, ``counts (N, K)``, ``labels (N,)`` as numpy."""
        return (torch.stack(list(self._I), dim=1).numpy(),
                torch.stack(list(self._counts)).numpy(),
                np.asarray(self._label))


def bin_counts(spikes: torch.Tensor, n_bins: int) -> torch.Tensor:
    """Spike trains ``(T, B)`` -> counts ``(B, K)`` in the readout's time bins."""
    T, B = spikes.shape
    Tk = (T // n_bins) * n_bins
    return spikes.detach()[:Tk].reshape(n_bins, Tk // n_bins, B).sum(dim=1).T


def replay_head(head: nn.Module, buf: TrialBuffer, opt: torch.optim.Optimizer,
                steps: int, batch: int, generator: Optional[torch.Generator] = None,
                loss_fn: Optional[nn.Module] = None) -> Optional[float]:
    """``steps`` head-only cross-entropy updates on samples from ``buf``.
    Only the head's parameters change (the features are stored, detached).
    Returns the mean loss, or None if nothing ran."""
    if steps <= 0 or len(buf) == 0:
        return None
    loss_fn = loss_fn or nn.CrossEntropyLoss()
    total = 0.0
    for _ in range(steps):
        f, y = buf.sample(min(batch, max(len(buf), 1)), generator)
        opt.zero_grad(set_to_none=True)
        loss = loss_fn(head(f), y)
        loss.backward()
        opt.step()
        total += loss.item()
    return total / steps


def count_report(buf: TrialBuffer, digits: Sequence[int], *, silent_below: float = 0.2,
                 bin_pA: float = 25.0, min_trials: int = 8, drop: float = 0.85):
    """Per-class mean spike count, and spike count vs mean current.

    Returns ``(lines, info)``. ``info["silent"]``: digits whose mean count is
    below ``silent_below``; a spikes-only readout cannot tell two of them
    apart. ``info["fI_peak_obs_pA"]``: centre of the current bin with the
    most spikes; ``info["block_pA"]`` is set when a higher-current bin
    (>= ``min_trials`` trials) has fallen below ``drop`` x that peak, which
    is what depolarization block looks like. This is a report only: the
    rail is never changed during a run.
    """
    lines, info = [], dict(silent=[], fI_peak_obs_pA=None, block_pA=None)
    if len(buf) == 0:
        return lines, info
    I, C, y = buf.arrays()
    tot = C.sum(axis=1)
    per = []
    for c, d in enumerate(digits):
        m = y == c
        if m.any():
            mc = float(tot[m].mean())
            per.append(f"{d}:{mc:.2f}")
            if mc < silent_below:
                info["silent"].append(int(d))
    lines.append("[cell] spikes per trial by digit  " + "  ".join(per))
    if len(info["silent"]) > 1:
        lines.append(f"[cell] WARNING: digits {info['silent']} are all silent; a spikes-only "
                     f"readout cannot separate them")
    # Count vs current: the mean over the last 80% of each trial (after the
    # membrane has charged), binned.
    I_mean = I[I.shape[0] // 5:].mean(axis=0)
    edges = np.floor(I_mean / bin_pA).astype(int)
    stats = []
    for e in np.unique(edges):
        m = edges == e
        if m.sum() >= min_trials:
            stats.append(((e + 0.5) * bin_pA, float(tot[m].mean()), int(m.sum())))
    if stats:
        k = int(np.argmax([s[1] for s in stats]))
        peak_I, peak_c, _ = stats[k]
        info["fI_peak_obs_pA"] = float(peak_I)
        later = [s for s in stats[k + 1:] if s[1] < drop * peak_c]
        if peak_c > 0 and later:
            info["block_pA"] = float(peak_I)
            lines.append(f"[cell] WARNING: spike count falls above ~{peak_I:.0f} pA "
                         f"({peak_c:.2f} -> {later[-1][1]:.2f} at {later[-1][0]:.0f} pA): "
                         f"depolarization block? Consider --max-abs-pA {peak_I:.0f} "
                         f"on the next run.")
    return lines, info


__all__ = ["TrialBuffer", "bin_counts", "replay_head", "count_report"]
