"""Contract tests for ``NiDAQClampLayer`` on the dummy backend.

Every test forces ``use_dummy=True`` so the suite runs without an NI card.
The dummy implements the same ctypes-facing API as ``ni_torch``, so shape
and protocol regressions caught here apply to the real backend too.
"""
import os
import sys
import warnings

import pytest
import torch

_HERE = os.path.dirname(os.path.abspath(__file__))
_SNN = os.path.abspath(os.path.join(_HERE, os.pardir))
if _SNN not in sys.path:
    sys.path.insert(0, _SNN)

from ni_torch_layer import ClampOut, NiDAQClampLayer  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)


@pytest.fixture
def make_layer():
    """Factory that builds dummy layers and always closes them."""
    made = []

    def _make(**kw):
        kw.setdefault("use_dummy", True)
        layer = NiDAQClampLayer(dt_ms=0.1, **kw)
        made.append(layer)
        return layer

    yield _make
    for layer in made:
        layer.close()
    if made:
        made[0].backend.reset_cell()


def test_1d_shape_contract(make_layer):
    out = make_layer()(torch.linspace(-20.0, 20.0, 100))
    assert isinstance(out, ClampOut)
    assert out.V.shape == (100,) and out.spikes.shape == (100,)
    assert out.baseline.shape == ()
    assert torch.isfinite(out.V).all()


def test_2d_shape_contract(make_layer):
    out = make_layer()(torch.zeros(50, 4))
    assert out.V.shape == (50, 4) and out.spikes.shape == (50, 4)
    assert out.baseline.shape == (4,)


def test_settle_removed_and_baseline_at_rest(make_layer):
    layer = make_layer(settle_ms=20.0)
    out = layer(torch.zeros(30, 2))
    assert out.V.shape == (30, 2)               # settle samples are not returned
    EL = layer.backend.get_cell()["EL"]
    assert torch.allclose(out.baseline, torch.full((2,), EL, dtype=out.baseline.dtype),
                          atol=1e-4)


def test_raw_v_not_masked_by_latch(make_layer):
    """A strong step gives real spikes; V is never pinned to a reset value."""
    layer = make_layer()
    out = layer(torch.full((2000,), 300.0))
    vpeak = layer.backend.get_cell()["vpeak"]
    n_spk = int(out.spikes.sum())
    assert n_spk > 5
    # every detected onset is a dummy spike step, and vice versa
    assert n_spk == int((out.V >= vpeak - 1e-9).sum())
    assert set(out.spikes.unique().tolist()) <= {0.0, 1.0}


def test_ao_left_at_zero_after_forward(make_layer):
    layer = make_layer()
    layer(torch.full((100, 3), 150.0))
    assert layer.backend.last_current_pA() == 0.0


def test_steps_per_call(make_layer):
    layer = make_layer(settle_ms=10.0)
    # 100 settle steps per trial plus a 10-step (1 ms) zero tail
    assert layer.steps_per_call(T=50, B=3) == 3 * (100 + 50) + 10


def test_detach_grad_mode_blocks_grad(make_layer):
    I = torch.full((32,), 10.0, requires_grad=True)
    out = make_layer(grad_mode="detach")(I)
    assert not out.V.requires_grad and not out.spikes.requires_grad


def test_surrogate_grad_mode_is_identity(make_layer):
    I = torch.full((32,), 10.0, requires_grad=True)
    make_layer(grad_mode="surrogate")(I).V.sum().backward()
    assert torch.allclose(I.grad, torch.ones_like(I))


def test_twin_forward_is_measured_and_grads_positive(make_layer):
    layer = make_layer(grad_mode="twin")
    I = torch.full((2000, 2), 250.0, requires_grad=True)
    out = layer(I)
    # forward values are the measured ones: binary spikes, real spike peaks
    assert set(out.spikes.detach().unique().tolist()) <= {0.0, 1.0}
    assert out.V.max().item() == pytest.approx(layer.backend.get_cell()["vpeak"])
    out.V.mean().backward(retain_graph=True)
    assert (I.grad > 0).all()
    I.grad = None
    out.spikes.sum().backward()
    assert (I.grad > 0).all()


def test_no_grad_skips_twin(make_layer):
    layer = make_layer(grad_mode="twin")
    I = torch.full((20,), 10.0, requires_grad=True)
    with torch.no_grad():
        out = layer(I)
    assert not out.V.requires_grad


def test_invalid_grad_mode():
    with pytest.raises(ValueError, match="grad_mode"):
        NiDAQClampLayer(dt_ms=0.1, use_dummy=True, grad_mode="bogus")


def test_singleton_enforcement(make_layer):
    make_layer()
    with pytest.raises(RuntimeError, match="already active"):
        NiDAQClampLayer(dt_ms=0.1, use_dummy=True)


def test_backend_name_is_dummy(make_layer):
    assert "dummy" in make_layer().backend_name.lower()


def test_twin_spike_gradient_survives_far_below_rheobase():
    """Silent classes must still get spike gradient (spikes-only readout)."""
    from cell_twin import CellTwin
    twin = CellTwin(0.1, soft_pA=10.0)                     # rheobase 133 pA, narrowest tested
    I = torch.full((500, 2), -70.0, requires_grad=True)    # ~200 pA below rheobase
    _, r = twin(I, torch.full((2,), -0.07))
    r.sum().backward()
    g_far = I.grad.abs().mean().item()
    I2 = torch.full((500, 2), 300.0, requires_grad=True)
    _, r2 = twin(I2, torch.full((2,), -0.07))
    r2.sum().backward()
    assert g_far > 1e-4 * I2.grad.abs().mean().item()      # softplus gave ~2e-9
    assert (r >= 0).all()


def test_twin_tau_spk_default_matches_old_model():
    """tau_spk_ms=None: the rate path is filtered with tau_m, as before."""
    import math
    from cell_twin import CellTwin, softrect
    twin = CellTwin(0.1)
    I = torch.rand(400, 3, dtype=torch.float64) * 300
    V, r = twin(I, torch.zeros(3, dtype=torch.float64))
    a = math.exp(-0.1 / 20.0)                       # the old kernel, built with pow
    import numpy as np
    h = (1 - a) * a ** np.arange(400.0)
    I_f = torch.stack([torch.from_numpy(np.convolve(I[:, b].numpy(), h)[:400])
                       for b in range(3)], dim=1)
    rate = 0.4 * 30 * softrect((I_f - 133.0) / 30)
    assert torch.allclose(r, rate * 1e-4, rtol=1e-9, atol=1e-12)
    assert torch.allclose(V, I_f * 150e-6, rtol=1e-9, atol=1e-12)


def test_twin_set_params_invalidates_kernel_cache():
    from cell_twin import CellTwin
    twin = CellTwin(0.1, rheobase_pA=50.0)
    I = torch.full((300, 1), 120.0)
    _, r1 = twin(I, torch.zeros(1))
    twin.set_params(tau_spk_ms=2.0)
    _, r2 = twin(I, torch.zeros(1))
    assert r2[:100].sum() > 1.5 * r1[:100].sum()    # faster spike path fires earlier
    twin.set_params(tau_spk_ms=None)
    _, r3 = twin(I, torch.zeros(1))
    assert torch.equal(r1, r3)
    with pytest.raises(KeyError):
        twin.set_params(bogus=1.0)
