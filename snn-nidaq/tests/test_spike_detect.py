"""Unit tests for ``detect_spikes`` (onset detection on raw V)."""
import os
import sys

import numpy as np

_SNN = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
if _SNN not in sys.path:
    sys.path.insert(0, _SNN)

from ni_torch_layer import detect_spikes  # noqa: E402

DT_MS = 0.1
REFR = int(2.0 / DT_MS)


def _trace_with_spikes(onsets, n=5000, noise_mV=0.5, seed=0):
    rng = np.random.default_rng(seed)
    v = -0.070 + rng.normal(0, noise_mV * 1e-3, n)
    shape = np.array([-0.040, -0.010, 0.025, 0.010, -0.030, -0.060])   # ~0.6 ms AP
    for i in onsets:
        v[i:i + len(shape)] = shape + rng.normal(0, noise_mV * 1e-3, len(shape))
    return v


def test_counts_known_spikes_in_noise():
    onsets = [400, 900, 1500, 1530, 2600, 4000]          # 1500/1530: 3 ms apart
    v = _trace_with_spikes(onsets)
    spk = detect_spikes(v, -0.020, REFR)
    assert spk.sum() == len(onsets)
    assert set(np.flatnonzero(spk) - np.array(onsets)) <= {0, 1}


def test_refractory_merges_threshold_jitter():
    v = np.full(100, -0.070)
    v[10], v[11], v[12], v[13] = -0.019, -0.021, -0.015, 0.02   # crosses twice in 0.3 ms
    assert detect_spikes(v, -0.020, REFR).sum() == 1
    assert detect_spikes(v, -0.020, 1).sum() == 2


def test_trace_starting_above_threshold_counts_onset_at_zero():
    v = np.full(50, -0.070)
    v[:3] = 0.01
    spk = detect_spikes(v, -0.020, REFR)
    assert spk[0] == 1 and spk.sum() == 1


def test_empty_and_flat():
    assert detect_spikes(np.array([]), -0.02, REFR).size == 0
    assert detect_spikes(np.full(100, -0.07), -0.02, REFR).sum() == 0
