"""Fit a differentiable spiking proxy (``sLIFin``) to a target neuron.

The target is either the offline brian2 ``lif_model`` from
``ni_interface/lif_tester.py`` (default), or the live rig via
:class:`NiDAQClampLayer` (``--use-daq``). The loss is a spike-only van
Rossum distance plus a membrane-MSE regulariser (``--mem-weight 0`` for a
pure spike-timing fit). See :func:`utils_snn.fit_proxy`.

Run::

    cd snn-nidaq
    python fit_proxy.py                         # offline brian2 LIF target
    python fit_proxy.py --use-daq --use-dummy   # dummy DAQ backend
    python fit_proxy.py --use-daq               # real cell
"""
import argparse
import faulthandler
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import torch
import torch.nn as nn

faulthandler.enable()  # to debug seg faults and timeouts

_HERE = os.path.dirname(os.path.abspath(__file__))
_NI_DIR = os.path.abspath(os.path.join(_HERE, os.pardir, "ni_interface"))
if _NI_DIR not in sys.path:
    sys.path.insert(0, _NI_DIR)

import utils_snn as utils  # noqa: E402

device = torch.device("cuda") if torch.cuda.is_available() else torch.device("cpu")

dt = 0.0001
num_steps = int(0.25 * (1 / dt))


class proxy_net(nn.Module):
    def __init__(self) -> None:
        super().__init__()
        self.scale_fator = nn.Parameter(torch.tensor(1.0))
        self.lif1 = utils.sLIFin(0.1, 30, -50, 0.0002, 0.1, 0.1, -20)
        self.tanh = nn.Tanh()

    def forward(self, x):
        """Run the proxy over a current batch ``(B, T)``.

        Returns ``(spikes, mem)`` each shaped ``(T, B)``.
        """
        syn1, mem1, psc1 = self.lif1.reset_mem()
        spikes_rec = []
        mem_rec = []
        for step in range(x.shape[1]):
            cur1 = x[:, step]
            spk1, syn1, mem1, psc1 = self.lif1(cur1 * self.scale_fator, syn1, mem1, psc1)
            mem1 = self.tanh(mem1)
            spikes_rec.append(spk1)
            mem_rec.append(mem1)
        return torch.stack(spikes_rec, dim=0), torch.stack(mem_rec, dim=0)


def make_real_neuron(daq_layer):
    """Return ``real_neuron(cur)`` driving ``daq_layer``, or brian2 if None."""
    if daq_layer is None:
        from lif_tester import lif_model

    def real_neuron(cur):
        """Target neuron driven by current batch ``cur`` ``(B, T)``.

        Returns ``(spikes, mem)`` each ``(T, B)`` with ``mem`` normalised
        to ~[0, 1] over the [-70, -40] mV span.
        """
        out_mem = []
        spk_ = []
        for b in range(cur.shape[0]):
            series = cur[b]
            if daq_layer is None:
                # Offline proxy via brian2 LIF model.
                resp, spikes = lif_model(series.detach().cpu().numpy() * 1000, dt=dt)
            else:
                # Real DAQ via NiDAQClampLayer. Convert the (units-free)
                # network signal to pA the same way lif_model does
                # internally (input * 1000) and feed it through the clamp.
                # Spikes are taken from libni's proxy-spike flag if
                # enabled, else zeros.
                I_pA = (series.detach().cpu() * 1000.0).to(torch.float32)
                with torch.no_grad():
                    v_volts = daq_layer(I_pA).cpu().numpy()
                resp = v_volts * 1000.0  # V -> mV (parity with lif_model)
                spikes = (
                    daq_layer.last_spikes.cpu().numpy()
                    if daq_layer.last_spikes is not None
                    else np.zeros_like(resp)
                )
            out_mem.append(torch.as_tensor(resp, dtype=torch.float32, device=device))
            spk_.append(torch.as_tensor(spikes, dtype=torch.float32, device=device))

        real_mem = torch.stack(out_mem, dim=1)          # (T, B)
        real_mem = (real_mem - -70) / (-40 - -70)
        real_spk = torch.stack(spk_, dim=1)             # (T, B)
        return real_spk, real_mem

    return real_neuron


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--use-daq", action="store_true",
                   help="Drive the NI card via NiDAQClampLayer instead of "
                        "the offline brian2 lif_model.")
    p.add_argument("--use-dummy", action="store_true",
                   help="With --use-daq, force the ni_torch_dummy backend "
                        "(no hardware required).")
    p.add_argument("--n-iter", type=int, default=600)
    p.add_argument("--lr", type=float, default=5e-2)
    p.add_argument("--mem-weight", type=float, default=1.0,
                   help="Weight of the membrane-MSE term; 0 = spike-only fit.")
    p.add_argument("--batch-size", type=int, default=4)
    p.add_argument("--no-plot", action="store_true",
                   help="Disable live plotting (headless runs).")
    return p.parse_args()


def main():
    args = parse_args()

    def input_gen():
        inp = torch.randn(args.batch_size, num_steps, device=device)
        inp[:, 200:-200] += 0.25   # step-current epoch in the middle
        return inp

    # Live-plotting callback (keeps fit_proxy itself headless).
    loss_hist = []

    def _plot_cb(it, loss, t):
        loss_hist.append(loss)
        plt.figure(num=1)
        plt.clf()
        plt.plot(t["proxy_mem"].detach().cpu().numpy()[:, 0], label="proxy")
        plt.plot(t["real_mem"].detach().cpu().numpy()[:, 0], label="real")
        plt.legend()
        plt.pause(0.01)
        plt.figure(num=3)
        plt.clf()
        plt.plot(t["proxy_spk"].detach().cpu().numpy()[:, 0], label="proxy")
        plt.plot(t["real_spk"].detach().cpu().numpy()[:, 0] + 1, label="real")
        plt.legend()
        plt.pause(0.01)
        plt.figure(num=2)
        plt.clf()
        plt.plot(loss_hist)
        plt.pause(0.01)

    daq_layer = None
    if args.use_daq:
        from ni_torch_layer import NiDAQClampLayer
        daq_layer = NiDAQClampLayer(
            dt_ms=0.1, grad_mode="detach", use_dummy=args.use_dummy,
        )

    try:
        network = proxy_net().to(device)
        hist = utils.fit_proxy(
            network, make_real_neuron(daq_layer), input_gen,
            n_iter=args.n_iter, lr=args.lr, spike_loss="vanrossum",
            mem_weight=args.mem_weight, tau=5e-3, dt=dt, device=device,
            callback=None if args.no_plot else _plot_cb,
        )
    finally:
        if daq_layer is not None:
            daq_layer.close()

    if not args.no_plot:
        plt.figure()
        plt.plot(hist)
        plt.show()


if __name__ == "__main__":
    main()
