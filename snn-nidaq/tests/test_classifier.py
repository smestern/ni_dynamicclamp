"""Model-level tests for ``SNN_DAQ_Classifier``, plus the calibration analysis
and checkpoint helpers. Dummy backend only, and no MNIST download."""
import math
import os
import sys
import warnings

import numpy as np
import pytest
import torch

_SNN = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
if _SNN not in sys.path:
    sys.path.insert(0, _SNN)

import common  # noqa: E402
from calibrate_cell import analyse  # noqa: E402
from classifier_model import SNN_DAQ_Classifier  # noqa: E402
from ni_torch_layer import ClampOut, NiDAQClampLayer  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)


@pytest.fixture
def clamp():
    layer = NiDAQClampLayer(dt_ms=0.1, use_dummy=True, grad_mode="twin", settle_ms=10.0)
    try:
        yield layer
    finally:
        layer.close()


def _model(clamp, **kw):
    kw.setdefault("num_steps", 200)
    kw.setdefault("n_bins", 4)
    return SNN_DAQ_Classifier(clamp, num_hidden=16, num_classes=3, **kw)


def test_forward_shapes_and_trace(clamp):
    model = _model(clamp)
    x = torch.rand(5, 784)
    logits, tr = model(x, return_trace=True)
    assert logits.shape == (5, 3)
    assert tr["I"].shape == (200, 5) and tr["V"].shape == (200, 5)
    assert tr["spikes"].shape == (200, 5) and tr["baseline"].shape == (5,)
    assert tr["feats"].shape == (5, 4)           # spikes-only readout: K features
    assert _model(clamp, readout="both")(x, return_trace=True)[1]["feats"].shape == (5, 8)
    assert tr["drive"].shape == (20, 5)          # encoder resolution (1 ms)


def test_end_to_end_grad_reaches_encoder(clamp):
    model = _model(clamp)
    model(torch.rand(3, 784)).sum().backward()
    assert model.fc1.weight.grad is not None
    assert model.fc1.weight.grad.abs().sum() > 0


def test_current_is_bounded_and_piecewise_constant(clamp):
    model = _model(clamp, max_abs_pA=100.0, gain_pA=1e4)
    I = model.current(torch.rand(2, 784))
    assert I.abs().max() <= 100.0
    # zero-order hold: each encoder step repeats over ratio=10 DAQ steps
    assert torch.equal(I[0:10], I[0:1].expand(10, -1))


def test_rail_loss_zero_inside_knee_and_pulls_back_outside(clamp):
    model = _model(clamp, max_abs_pA=100.0)
    inside = torch.tensor([[-100.0, 0.0, 99.0]])
    assert model.rail_loss(inside).item() == 0.0
    d = torch.tensor([[-300.0, 50.0, 250.0]], requires_grad=True)
    loss = model.rail_loss(d)
    assert loss.item() == pytest.approx((2.0 ** 2 + 0 + 1.5 ** 2) / 3)
    loss.backward()
    # gradient descent moves out-of-rail drive back towards zero, leaves the rest
    assert d.grad[0, 0] < 0 and d.grad[0, 1] == 0 and d.grad[0, 2] > 0


def test_encoder_decays_stay_below_one(clamp):
    model = _model(clamp)
    assert 0 < model.lif1.alpha.item() < 1 and 0 < model.lif1.beta.item() < 1
    learn = _model(clamp, learn_decay=True)
    with torch.no_grad():
        learn.lif1.beta.fill_(1.2)
    learn.project_()
    assert learn.lif1.beta.item() < 1


def test_features_have_no_cross_feature_normalisation(clamp):
    """Spike-count features must not change the V features, and must be monotonic."""
    model = _model(clamp, readout="both")
    T, B = 200, 3
    V = torch.full((T, B), -0.060)
    spikes = torch.zeros(T, B)
    spikes[::50, 1] = 1.0             # 1 spike per bin
    spikes[::5, 2] = 1.0              # 10 spikes per bin
    f = model.features(ClampOut(V, spikes, torch.full((B,), -0.070)))
    K = model.n_bins
    assert torch.allclose(f[:, :K], torch.full((B, K), 1.0))     # 10 mV / 10
    assert (f[0, K:] < f[1, K:]).all() and (f[1, K:] < f[2, K:]).all()


def test_spike_readout_ignores_membrane_potential(clamp):
    """Default readout: only spikes reach the head; V and baseline do not."""
    model = _model(clamp)
    T, B = 200, 2
    spikes = torch.zeros(T, B)
    spikes[10, 0] = spikes[120, 1] = 1.0
    f1 = model.features(ClampOut(torch.full((T, B), -0.070), spikes, torch.full((B,), -0.070)))
    f2 = model.features(ClampOut(torch.rand(T, B) * 0.1 - 0.1, spikes, torch.full((B,), -0.040)))
    assert torch.equal(f1, f2) and f1.shape == (B, 4)
    assert f1[0, 0] > 0 and f1[1, 2] > 0 and f1.sum() == 2 * torch.log1p(torch.tensor(1.0))
    with pytest.raises(ValueError, match="readout"):
        _model(clamp, readout="bogus")


def test_scale_operating_point(tmp_path):
    import argparse, json
    cell = dict(common.DEFAULT_CELL, R_MOhm=618.0)

    def ns(**kw):
        a = argparse.Namespace(gain_pA=50.0, max_abs_pA=350.0, scale_to_cell=True)
        vars(a).update(kw)
        return a
    # dummy-trained checkpoint (no cell_R_MOhm) on a 618 MOhm cell
    a = ns()
    k = common.scale_operating_point(a, cell, {"max_abs_pA": 350.0}, explicit=set())
    assert k == pytest.approx(150 / 618)
    assert a.gain_pA == pytest.approx(12.14, abs=0.01) and a.max_abs_pA == pytest.approx(84.95, abs=0.01)
    assert a.cell_R_MOhm == 618.0
    # values given on the CLI are never scaled
    a = ns(max_abs_pA=100.0)
    common.scale_operating_point(a, cell, {}, explicit={"max_abs_pA"})
    assert a.max_abs_pA == 100.0 and a.gain_pA == pytest.approx(50 * 150 / 618)
    # a checkpoint trained on this cell is not rescaled; nor with --no-scale-to-cell
    a = ns(gain_pA=12.0, max_abs_pA=85.0)
    assert common.scale_operating_point(a, cell, {"cell_R_MOhm": 618.0}, set()) == 1.0
    a = ns(scale_to_cell=False)
    assert common.scale_operating_point(a, cell, {}, set()) == 1.0 and a.max_abs_pA == 350.0
    # legacy rig config: R comes from its calibration JSON
    cj = tmp_path / "c_cell.json"
    cj.write_text(json.dumps(dict(common.DEFAULT_CELL, R_MOhm=618.0)))
    assert common.trained_R_MOhm({"backend": "real", "cell": str(cj)}) == 618.0
    assert common.trained_R_MOhm({"backend": "dummy"}) == 150.0


def test_legacy_checkpoint_reads_out_both(tmp_path, clamp):
    old = _model(clamp, readout="both")
    path = str(tmp_path / "old_best.pt")
    torch.save({"state_dict": old.state_dict(), "config": {"n_bins": 4}}, path)
    state, cfg = common.load_checkpoint(path)
    assert cfg["readout"] == "both"
    missing, unexpected = _model(clamp, readout=cfg["readout"]).load_state_dict(state, strict=False)
    assert not missing and not unexpected


def test_operating_point_not_in_state_dict(clamp):
    sd = _model(clamp).state_dict()
    assert "bias_pA" not in sd and "gain_pA" not in sd and "max_abs_pA" not in sd
    assert not any(k.startswith("daq.") for k in sd)


def test_bad_enc_dt_rejected(clamp):
    with pytest.raises(ValueError, match="multiple"):
        _model(clamp, enc_dt_ms=0.25)
    with pytest.raises(ValueError, match="divisible"):
        _model(clamp, num_steps=205)


def test_calibration_recovers_dummy_cell():
    layer = NiDAQClampLayer(dt_ms=0.1, use_dummy=True, settle_ms=100.0)
    try:
        cell = layer.backend.get_cell()
        amps = np.arange(-50.0, 301.0, 25.0)
        with torch.no_grad():
            out = layer(torch.from_numpy(np.tile(amps, (2000, 1))))
    finally:
        layer.close()
    res, raw, notes = analyse(amps, out.V.numpy() * 1e3, out.spikes.numpy(),
                              out.baseline.numpy() * 1e3, 0.1)
    rheo = (cell["vth"] - cell["EL"]) / cell["R"] * 1e12
    assert res["R_MOhm"] == pytest.approx(cell["R"] / 1e6, rel=0.05)
    assert res["tau_ms"] == pytest.approx(cell["tau"] * 1e3, rel=0.10)
    assert res["rheobase_pA"] == pytest.approx(rheo, rel=0.10)
    assert res["ap_thresh_mV"] == pytest.approx(cell["vth"] * 1e3, abs=2.0)
    assert res["spike_detect_mV"] < res["ap_peak_mV"]


def test_checkpoint_roundtrip_and_resolve(tmp_path, clamp):
    import argparse
    model = _model(clamp)
    path = str(tmp_path / "x_best.pt")
    common.save_checkpoint(path, model, {"num_hidden": 16, "n_bins": 4, "lr": 1.0,
                                         "readout": "spikes"})
    sd, cfg = common.load_checkpoint(path)
    assert set(sd) == set(model.state_dict())
    assert common.model_config(cfg) == {"num_hidden": 16, "n_bins": 4, "readout": "spikes"}
    args = argparse.Namespace(num_hidden=None, n_bins=7, enc_dt_ms=None)
    common.resolve(args, common.model_config(cfg))
    assert args.n_bins == 7            # CLI beats checkpoint
    assert args.num_hidden == 16       # checkpoint beats defaults
    assert args.enc_dt_ms == common.DEFAULTS["enc_dt_ms"]


def test_cli_rail_beats_legacy_checkpoint(tmp_path, clamp):
    """A checkpoint that still carries max_abs_pA in its state_dict must not
    override a smaller --max-abs-pA (safety rail)."""
    import argparse
    old = _model(clamp, max_abs_pA=350.0)
    sd = dict(old.state_dict(), max_abs_pA=torch.tensor(350.0))     # legacy layout
    path = str(tmp_path / "legacy_best.pt")
    torch.save({"state_dict": sd, "config": {"num_hidden": 16}}, path)
    state, cfg = common.load_checkpoint(path)
    assert "max_abs_pA" not in state and cfg["max_abs_pA"] == 350.0
    args = argparse.Namespace(max_abs_pA=85.0)
    common.resolve(args, common.model_config(cfg))
    assert args.max_abs_pA == 85.0
    new = _model(clamp, max_abs_pA=args.max_abs_pA, gain_pA=1e4)
    missing, unexpected = new.load_state_dict(state, strict=False)
    assert not missing and not unexpected
    assert new.current(torch.rand(2, 784)).abs().max() <= 85.0


def test_trace_recorder_roundtrip(tmp_path, clamp):
    from classifier_model import evaluate
    model = _model(clamp)
    rec = common.TraceRecorder()
    x, y = torch.rand(3, 784), torch.tensor([0, 2, 1])
    logits, tr = model(x, return_trace=True)
    rec.add(1, "train", x, y, logits, tr)
    loader = [(torch.rand(2, 784), torch.tensor([1, 1]))]
    evaluate(model, loader, record=rec.hook(1, "test"))
    assert len(rec) == 5
    path = rec.save(str(tmp_path / "t_traces.npz"), dt_ms=0.1, digits=[0, 1, 7])
    d = np.load(path)
    assert d["V_mV"].shape == (5, 200) and d["I_pA"].shape == (5, 200)
    assert d["spikes"].shape == (5, 200) and d["image"].shape == (5, 784)
    assert d["split"].tolist() == [0, 0, 0, 1, 1]
    assert d["label"].tolist() == [0, 2, 1, 1, 1]
    # V is stored in mV, matching the trace in volts
    assert np.allclose(d["V_mV"][0], tr["V"][:, 0].detach().numpy() * 1e3, atol=1e-3)
    assert list(d["digits"]) == [0, 1, 7]
    assert common.TraceRecorder().save(str(tmp_path / "empty.npz")) is None


def test_asymmetric_rail(clamp):
    model = _model(clamp, max_abs_pA=300.0, neg_abs_pA=40.0, gain_pA=1e4)
    I = model.current(torch.rand(4, 784))
    assert I.max() <= 300.0 and I.min() >= -40.0
    d = torch.tensor([[-1000.0, -10.0, 0.0, 10.0, 1000.0]])
    out = model.squash(d)[0].tolist()
    assert out[0] == pytest.approx(-40.0, abs=1e-3) and out[4] == pytest.approx(300 * math.tanh(1000 / 300))
    assert out[1] == pytest.approx(-40 * math.tanh(10 / 40)) and out[2] == 0.0
    # slope 1 through zero on both sides (continuous, no kink in the code)
    assert out[3] == pytest.approx(300 * math.tanh(10 / 300))
