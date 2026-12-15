"""Head replay, the trial buffer, the per-epoch report and the twin's spike fit."""
import os
import sys

import numpy as np
import pytest
import torch
import torch.nn as nn

_SNN = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
if _SNN not in sys.path:
    sys.path.insert(0, _SNN)

from cell_twin import CellTwin, fit_spike_model  # noqa: E402
from replay import TrialBuffer, bin_counts, count_report, replay_head  # noqa: E402


def _fill(buf, n, B=4, F=10, T=50, K=10, seed=0):
    g = torch.Generator().manual_seed(seed)
    for _ in range(n):
        y = torch.randint(3, (B,), generator=g)
        feats = torch.randn(B, F, generator=g) + y[:, None].float()   # separable
        I = torch.full((T, B), 100.0)
        counts = torch.ones(B, K)
        buf.add(feats, y, I, counts)


def test_buffer_is_fifo_with_capacity():
    buf = TrialBuffer(10)
    _fill(buf, 2, B=4)
    assert len(buf) == 8
    _fill(buf, 2, B=4)
    assert len(buf) == 10
    f, y = buf.sample(7, torch.Generator().manual_seed(0))
    assert f.shape == (7, 10) and y.shape == (7,) and y.dtype == torch.long
    I, C, lab = buf.arrays()
    assert I.shape == (50, 10) and C.shape == (10, 10) and lab.shape == (10,)


def test_bin_counts():
    s = torch.zeros(100, 2)
    s[5, 0] = s[15, 0] = s[95, 1] = 1
    c = bin_counts(s, 10)
    assert c.shape == (2, 10) and c[0, 0] == 1 and c[0, 1] == 1 and c[1, 9] == 1


def test_replay_trains_only_the_head():
    torch.manual_seed(0)
    enc = nn.Linear(5, 10)
    head = nn.Sequential(nn.Linear(10, 32), nn.ReLU(), nn.Linear(32, 3))
    buf = TrialBuffer(400)
    _fill(buf, 100)
    enc0 = [p.clone() for p in enc.parameters()]
    opt = torch.optim.Adam(head.parameters(), lr=1e-2)
    f, y = buf.sample(400, torch.Generator().manual_seed(1))
    before = nn.functional.cross_entropy(head(f), y).item()
    replay_head(head, buf, opt, 200, 32, torch.Generator().manual_seed(2))
    after = nn.functional.cross_entropy(head(f), y).item()
    assert after < 0.5 * before
    assert all(torch.equal(a, b) for a, b in zip(enc0, enc.parameters()))
    assert replay_head(head, TrialBuffer(3), opt, 5, 8) is None


def test_split_optimizers_equal_one_adam():
    """Replay off: encoder Adam + head Adam at the same lr == one Adam."""
    def make():
        torch.manual_seed(0)
        return nn.Sequential(nn.Linear(4, 8), nn.Tanh(), nn.Linear(8, 3))
    a, b = make(), make()
    opt_a = torch.optim.Adam(a.parameters(), lr=1e-2)
    opt_b1 = torch.optim.Adam(b[0].parameters(), lr=1e-2)
    opt_b2 = torch.optim.Adam(b[2].parameters(), lr=1e-2)
    x, y = torch.randn(16, 4), torch.randint(3, (16,))
    for _ in range(5):
        for m, opts in ((a, [opt_a]), (b, [opt_b1, opt_b2])):
            for o in opts:
                o.zero_grad()
            nn.functional.cross_entropy(m(x), y).backward()
            for o in opts:
                o.step()
    assert all(torch.equal(p, q) for p, q in zip(a.parameters(), b.parameters()))


def test_count_report_flags_silent_classes_and_block():
    buf = TrialBuffer(1000)
    T, K = 50, 10
    # digit index 0, 1 silent; 2 spiking; counts rise to 200 pA then fall
    for lvl, cnt, lab in [(-30, 0, 0), (-30, 0, 1), (100, 2, 2), (200, 4, 2), (275, 2, 2)]:
        for _ in range(10):
            c = torch.zeros(1, K)
            c[0, 0] = cnt
            buf.add(torch.zeros(1, K), torch.tensor([lab]), torch.full((T, 1), float(lvl)), c)
    lines, info = count_report(buf, (3, 9, 1))
    assert info["silent"] == [3, 9] and any("cannot separate" in l for l in lines)
    assert info["fI_peak_obs_pA"] == pytest.approx(212.5) and info["block_pA"] == 212.5
    assert any("depolarization block" in l for l in lines)


def _synthetic_trials(N=1000, T=100, seed=0, **true):
    torch.manual_seed(seed)
    tw = CellTwin(1.0, **true)
    lvl = torch.empty(N).uniform_(-40, 220)
    I = lvl.repeat(T, 1).double()
    _, r = tw(I, torch.zeros(N, dtype=torch.float64))
    return I, torch.poisson(r.T.reshape(N, 10, T // 10).sum(-1))


def test_fit_spike_model_recovers_known_twin():
    true = dict(R_MOhm=700., tau_ms=30., rheobase_pA=60., fI_slope_Hz_per_pA=0.25,
                soft_pA=30., tau_spk_ms=4.)
    I, C = _synthetic_trials(**true)
    start = dict(true, rheobase_pA=90., fI_slope_Hz_per_pA=0.12, tau_spk_ms=None)
    new, info = fit_spike_model(I, C, 1.0, start)
    assert new["rheobase_pA"] == pytest.approx(60.0, rel=0.15)
    assert new["fI_slope_Hz_per_pA"] == pytest.approx(0.25, rel=0.15)
    assert new["tau_spk_ms"] == pytest.approx(4.0, rel=0.3)
    assert new["soft_pA"] == 30.0 and info["nll_after"] < info["nll_before"]
    assert info["count_ratio"] == pytest.approx(1.0, abs=0.05)
    # holding rheobase: only the listed keys move
    new2, _ = fit_spike_model(I, C, 1.0, start, fit=("fI_slope_Hz_per_pA", "tau_spk_ms"))
    assert new2["rheobase_pA"] == 90.0


def test_fit_spike_model_skips_thin_data():
    I, C = _synthetic_trials(N=20, R_MOhm=700., tau_ms=30., rheobase_pA=60.,
                             fI_slope_Hz_per_pA=0.25, soft_pA=30., tau_spk_ms=4.)
    new, info = fit_spike_model(I, C, 1.0, CellTwin(1.0).params)
    assert new is None and "too few" in info["skipped"]
