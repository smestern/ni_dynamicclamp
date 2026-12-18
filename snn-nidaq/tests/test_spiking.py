"""The fully spiking network and the three-network comparison (dummy cell only)."""
import json
import os
import sys

import numpy as np
import pytest
import torch

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import common  # noqa: E402
import compare_on_cell as cmp  # noqa: E402
from cell_twin import CellTwin  # noqa: E402
from ni_torch_layer import NiDAQClampLayer  # noqa: E402
from spiking_model import SpikingClassifier, SpikingDecoder, psc_kernel  # noqa: E402


@pytest.fixture
def clamp():
    import ni_torch_dummy as dummy
    cell = common.load_cell(common.TYPICAL_CELL)
    dummy.set_cell(**common.lif_from_cell(cell))
    layer = NiDAQClampLayer(0.1, grad_mode="twin", twin=CellTwin.from_cell(0.1, cell),
                            use_dummy=True, spike_thresh_mV=-4.0)
    yield layer
    layer.close()
    dummy.reset_cell()


@pytest.fixture
def net(clamp):
    torch.manual_seed(0)
    return SpikingClassifier(clamp, max_abs_pA=250.0, neg_abs_pA=35.0)


def images(n=12, seed=0):
    """Blobs in different places: enough structure to drive different units."""
    g = torch.Generator().manual_seed(seed)
    x = torch.zeros(n, 28, 28)
    for i in range(n):
        r, c = torch.randint(0, 16, (2,), generator=g).tolist()
        x[i, r:r + 12, c:c + 8] = 1.0
    return x.reshape(n, -1)


def test_psc_shape():
    k = psc_kernel(0.5, 5.0, 0.1, 1000)
    assert k[0] == 0 and k.max() == pytest.approx(1.0)
    peak_ms = 0.1 * int(k.argmax())
    assert 1.0 < peak_ms < 1.6                              # ln(10) * 0.5 * 5 / 4.5 = 1.28 ms
    with pytest.raises(ValueError):
        psc_kernel(5.0, 0.5, 0.1, 100)


def test_one_spike_adds_one_psc(net):
    """A single unit spike gives one PSC of that unit's sign and size, and
    nothing before it: only spikes drive the cell."""
    for unit, which in ((0, 0), (net.w.numel() - 1, 1)):    # first is exc, last is inh
        S = torch.zeros(net.T_enc, 1, net.w.numel())
        S[20, 0, unit] = 1.0
        with torch.no_grad():
            cur = net.synaptic_current(S)
        assert cur[1 - which].abs().max() < 1e-3
        assert cur[which][:200].abs().max() < 1e-3
        assert float(cur[which].max()) == pytest.approx(
            float(net.w[unit].detach()) * net.psc_pA, rel=1e-3)
    S = torch.zeros(net.T_enc, 1, net.w.numel())
    with torch.no_grad():
        assert sum(c.abs().max() for c in net.synaptic_current(S)) == 0     # no holding current


def test_units_respect_the_refractory_period(net):
    with torch.no_grad():
        net.fc1.weight.abs_().mul_(50)                      # drive everything hard
        S = net.encode(torch.ones(2, 784))
    for tr in S.reshape(net.T_enc, -1).T:
        t = torch.nonzero(tr)[:, 0]
        assert (t[1:] - t[:-1]).min() > net.refractory


def test_current_stays_inside_the_rails(net):
    d = torch.tensor([[-1e4], [0.0], [1e4]])
    I = net.squash(d)
    assert I.min() >= -35.0 - 1e-3 and I.max() <= 250.0 + 1e-3


@pytest.mark.parametrize("seed", range(4))
def test_tuned_start_makes_the_cell_fire(clamp, seed):
    torch.manual_seed(seed)
    net = SpikingClassifier(clamp, max_abs_pA=250.0, neg_abs_pA=35.0)
    info = net.tune_(images(40), net_pA=112.0)
    assert 15 < info["unit_hz"] < 60
    assert info["exc_pA"] - info["inh_pA"] == pytest.approx(112.0, rel=0.1)
    assert info["psc_max_pA"] <= net.psc_max_pA + 1e-6
    with torch.no_grad():
        _, tr = net(images(10, seed=1), return_trace=True)
    assert tr["spikes"].sum(0).mean() > 0.3


def test_project_caps_synapses_and_keeps_signs(net):
    with torch.no_grad():
        net.w[:2] = torch.tensor([-1.0, 100.0])
    net.project_()
    assert net.w.min() >= 0 and float(net.w.max()) * net.psc_pA <= net.psc_max_pA + 1e-6


def test_decoder_sees_only_spikes_and_learns_from_silence():
    """Two classes, 'two spikes' and 'none': the answer must come from output spikes."""
    torch.manual_seed(0)
    dec = SpikingDecoder(2, 100)
    f = torch.zeros(20, 100)
    f[:10, 20] = f[:10, 60] = 1.0
    y = torch.tensor([0] * 10 + [1] * 10)
    opt = torch.optim.Adam(dec.parameters(), lr=1e-2)
    for _ in range(60):
        opt.zero_grad()
        torch.nn.functional.cross_entropy(dec(f), y).backward()
        opt.step()
    out = dec(f)
    assert (out.argmax(1) == y).all()
    counts = out - out.round()
    assert counts.abs().max() <= 0.0101                     # whole spikes + the tie-break


def _args(*extra):
    a = cmp.parse_args(["--trials", "16", "--n-final", "2", "--n-monitor", "1",
                        "--monitor-every", "8", "--n-repeat", "1", "--repeats", "2", *extra])
    cell, _ = cmp.resolve(a)
    return a, cell


def test_only_the_neuron_arm_changes_its_encoder():
    a, cell = _args()
    torch.manual_seed(0)
    clamp = common.build_clamp(a, cell)
    try:
        ref = cmp.build_net(vars(a), clamp)
        ref.tune_(images(20), net_pA=a.start_pA)
        arms = []
        for name in ("neuron", "decoder"):
            n = cmp.build_net(vars(a), clamp)
            n.load_state_dict(ref.state_dict())
            arms.append(cmp.Arm(name, n, a))
        x, y = images(4, seed=3), torch.tensor([0, 1, 2, 0])
        traces = [arm.train_batch(x, y, 0)[1] for arm in arms]
        # same start, images and input spikes: the cell gets the same current
        assert torch.equal(traces[0]["I"].detach(), traces[1]["I"])
        moved = [float((arm.net.fc1.weight - ref.fc1.weight).abs().max()) for arm in arms]
        assert moved[0] > 0 and moved[1] == 0
        assert torch.equal(arms[1].net.w, ref.w)
        assert all(float((arm.net.head.fc2.weight - ref.head.fc2.weight).abs().max()) > 0
                   for arm in arms)
    finally:
        clamp.close()


def test_real_backend_needs_a_calibration():
    with pytest.raises(SystemExit, match="calibrate_cell"):
        cmp.resolve(cmp.parse_args(["--backend", "real"]))


def test_no_holding_current_and_rails_from_the_calibration():
    a, cell = _args()
    assert a.bias_pA == 0.0
    assert a.max_abs_pA == cell["rail_pA"]
    assert a.neg_abs_pA == pytest.approx(25e3 / cell["R_MOhm"])


def test_full_comparison_writes_a_summary(tmp_path, monkeypatch):
    monkeypatch.setattr(sys, "argv", [
        "compare_on_cell.py", "--trials", "16", "--n-final", "2", "--n-monitor", "1",
        "--monitor-every", "8", "--n-repeat", "1", "--repeats", "2", "--out-dir", str(tmp_path)])
    cmp.main()
    f = [p for p in os.listdir(tmp_path) if p.endswith("_summary.json")]
    s = json.load(open(tmp_path / f[0]))
    for k in ("neuron", "decoder", "model", "neuron_minus_decoder", "neuron_minus_model",
              "swap", "repeats", "health"):
        assert k in s, k
    d = np.load(tmp_path / f[0].replace("_summary.json", "_traces.npz"))
    on_cell = {cmp.ARMS[i] for i in np.unique(d["arm"][d["phase"] == 0])}
    assert on_cell == {"neuron", "decoder"}                 # 'model' never trains on the cell
    final = d["phase"] == cmp.PHASES.index("final")
    assert [int((final & (d["arm"] == k)).sum()) for k in range(3)] == [6, 6, 6]
    train_img = {im.tobytes() for im in d["image"][d["phase"] == 0]}
    assert not any(im.tobytes() in train_img for im in d["image"][final])
    S = np.unpackbits(d["unit_spikes"], axis=-1)
    assert S.shape[1:] == (100, 64)


def test_ctrl_c_keeps_the_trial_count():
    """Ctrl-C during training on the cell returns the trials done so far."""
    a, _ = _args()

    class Stub:
        learn_encoder, calls = False, 0

        def train_batch(self, x, y, step):
            self.calls += 1
            if self.calls == 3:
                raise KeyboardInterrupt
            return None, None

    data = dict(train=(torch.zeros(16, 784), torch.zeros(16, dtype=torch.long)),
                monitor=(torch.zeros(0, 784), torch.zeros(0, dtype=torch.long)))
    real, cmp.test_interleaved = cmp.test_interleaved, lambda *k: {}
    try:
        assert cmp.train([Stub()], data, a, interruptible=True) == 8
        with pytest.raises(KeyboardInterrupt):
            cmp.train([Stub()], data, a)
    finally:
        cmp.test_interleaved = real


def test_windows_tile_the_trial_and_bound_the_units(clamp):
    net = SpikingClassifier(clamp, num_classes=3, num_hidden=40, num_steps=1000, unit_window_ms=15)
    for sel in (net.exc, ~net.exc):
        assert (net.slot[:, sel].sum(1) >= 1).all()         # E and I both cover every ms
    S = net.encode(torch.rand(4, 784))
    assert S.sum() > 0 and (S * (1 - net.slot)[:, None]).sum() == 0


def test_rearming_twin_prefers_pauses():
    import json
    import os
    import common
    from cell_twin import RearmingTwin
    with open(os.path.join(common.HERE, "cells/rearm_20261217.json")) as f:
        twin = RearmingTwin(0.1, rearm=json.load(f))
    steady = torch.full((2000, 1), 200.0, requires_grad=True)
    pulsed = torch.where(torch.arange(2000) % 300 < 200, 200.0, 0.0).unsqueeze(1)
    n = twin(steady, torch.zeros(1))[1].sum()
    assert 1 < n < 3 and 5 < twin(pulsed, torch.zeros(1))[1].sum() < 8      # cell: 2 and 7
    n.backward()
    assert steady.grad[500:1500].sum() < 0                  # steady drive: less is more


def test_pulse_protocol_and_rearm_fit_recover_a_known_cell():
    import calibrate_pulses as cp
    from cell_twin import bin_sum, fit_rearm, rearm_spikes
    I, kind, _ = cp.protocol(40.0, 175.0, 3, 40)
    assert I.min() == 0 and I.max() == 175 and I.shape == (200, 76)
    true = dict(tau_ms=6.0, threshold_pA=70.0, gain_Hz_per_pA=10.0, rearm_max_Hz=200.0,
                rearm_half_pA=50.0, rearm_tau_ms=5.0, rearm_width_pA=25.0, soft_pA=10.0)
    X = torch.tensor(I)
    C = bin_sum(rearm_spikes(X, true), 10)
    got = bin_sum(rearm_spikes(X, fit_rearm(I, C, 45.0)), 10)
    assert torch.corrcoef(torch.stack([got.flatten(), C.flatten()]))[0, 1] > 0.97
