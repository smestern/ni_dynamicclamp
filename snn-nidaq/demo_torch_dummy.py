"""Hardware-free PyTorch demo for the dynamic-clamp layer.

A toy training loop: a learnable current waveform is pushed through
``NiDAQClampLayer`` (dummy LIF backend, no NI card) and trained so that the
cell's subthreshold V follows a ramp. Gradients reach the current through
the cell twin (``grad_mode="twin"``).

Run::

    cd snn-nidaq
    python demo_torch_dummy.py

Use the real backend with ``use_dummy=False``; build ``libni.so`` first
(``cd ../ni_interface && bash compile_cpp``).
"""
from __future__ import annotations

import torch

from ni_torch_layer import NiDAQClampLayer


def main():
    torch.manual_seed(0)
    dt_ms = 0.1
    T = 500            # 50 ms per trial
    B = 4

    clamp = NiDAQClampLayer(dt_ms=dt_ms, grad_mode="twin", use_dummy=True,
                            settle_ms=50.0)

    # Learnable current, pA, shape (T, B). Starts flat at 20 pA.
    I = torch.nn.Parameter(torch.full((T, B), 20.0))
    opt = torch.optim.Adam([I], lr=2.0)

    # Target: ramp from rest to +12 mV over the trial (stays subthreshold).
    target_dv = torch.linspace(0.0, 0.012, T).unsqueeze(1).expand(T, B)

    for step in range(30):
        opt.zero_grad()
        out = clamp(I)
        dv = out.V - out.baseline            # volts above the pre-trial rest
        loss = ((dv - target_dv) ** 2).mean() * 1e6   # mV^2
        loss.backward()
        opt.step()
        if step % 5 == 0 or step == 29:
            print(f"step {step:3d}  loss={loss.item():8.3f} mV^2  "
                  f"I mean={I.mean().item():6.1f} pA  spikes={int(out.spikes.sum().item())}")

    clamp.close()
    print("done.")


if __name__ == "__main__":
    main()
