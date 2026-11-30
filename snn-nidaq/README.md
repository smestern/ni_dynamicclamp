# snn-nidaq: PyTorch / snnTorch in the loop with a real cell

This folder puts a living neuron (or a dummy stand-in) inside a PyTorch autograd graph. It has three parts:

- **`NiDAQClampLayer`** ([ni_torch_layer.py](ni_torch_layer.py)) is an `nn.Module` whose forward pass sends a current trace `I(t)` (pA) to the cell through the NI-DAQ and returns the measured `V(t)`. The DAQ step can't be differentiated, so you choose a gradient mode: `detach` (no gradient) or `surrogate` (identity pass-through).
- **MNIST "cell-as-bottleneck" classifier** ([classifier_model.py](classifier_model.py), [train_classifier.py](train_classifier.py)): an SNN encoder squeezes each image into a single current trace, the cell responds to it, and a small head classifies the cell's response.
- **Proxy fitting** ([fit_proxy.py](fit_proxy.py), [utils_snn.py](utils_snn.py)) trains a differentiable spiking model (`sLIFin`) to reproduce a target neuron's spike timing.

```
image (28x28)
  -> rate-encode to (T, B, 784) spikes
  -> Linear(784, H) -> snn.Synaptic LIF
  -> Linear(H, 1) -> BatchNorm -> ±max_abs_pA * tanh(...)   <-- 1-channel bottleneck (pA)
  -> NiDAQClampLayer (real or dummy)                         <-- the cell
  -> [mean, std, max, min of V, spike count] -> LayerNorm -> MLP -> class
```

## Setup

- Python packages: `torch`, `torchvision`, `snntorch`, `numpy` and `matplotlib`. You also need `POT` (imported as `ot`, used by `utils_snn.EMD`) and `brian2`, which the offline target in `fit_proxy.py` uses through `ni_interface/lif_tester.py`.
- **Real rig only:** build the shared library with `cd ../ni_interface && bash compile_cpp`, which produces `ni_interface/libni.so`. The rig also needs an NI card, `libnidaqmx` and a real-time kernel (see the [top-level readme](../readme.md)). If `libni.so` is missing, the layer **falls back to the dummy backend with a `RuntimeWarning`**, so watch for the `[daq] backend=...` line at startup.
- MNIST downloads automatically to `<repo>/data/mnist` the first time you run anything.

Run every command below from inside `snn-nidaq/`.

## What to run when

| Script | Hardware? | Purpose | Typical command |
|---|---|---|---|
| `tests/` | no | Shape and gradient contract of `NiDAQClampLayer` (dummy backend) | `pytest tests/` |
| `demo_torch_dummy.py` | no | Smallest example of the layer inside a training loop | `python demo_torch_dummy.py` |
| `train_classifier.py` | optional | Train or evaluate the MNIST classifier | `python train_classifier.py [--backend real]` |
| `debug_plot.py` | optional | Plot input image, bottleneck `I(t)` and cell `V(t)` for one sample per class | `python debug_plot.py --init-from runs/<ts>_classifier.pt` |
| `fit_proxy.py` | optional | Fit the `sLIFin` proxy to a brian2 LIF, the dummy, or the real cell | `python fit_proxy.py [--use-daq [--use-dummy]]` |

## Recommended workflow

1. **Smoke test** after any change to the layer or its backends:
   ```bash
   pytest tests/
   python demo_torch_dummy.py
   ```
2. **Train offline** on the dummy backend. This is the default and needs no hardware:
   ```bash
   python train_classifier.py
   ```
3. **Inspect** what the network sends to the cell and what comes back:
   ```bash
   python debug_plot.py --init-from runs/<ts>_classifier.pt
   ```
4. **Dry run on the rig.** This checks wiring and thresholds without training:
   ```bash
   python train_classifier.py --backend real --no-train --init-from runs/<ts>_classifier.pt
   python debug_plot.py --backend real --init-from runs/<ts>_classifier.pt
   ```
5. **Train on the rig**, warm-started from the offline weights to save cell time:
   ```bash
   python train_classifier.py --backend real --init-from runs/<ts>_classifier.pt
   ```
6. **Fit a proxy** (a separate line of work from the classifier):
   ```bash
   python fit_proxy.py                         # offline brian2 LIF target
   python fit_proxy.py --use-daq               # real cell
   ```

`train_classifier.py --backend {dummy,real}` loads a per-backend **preset**: `PRESETS` at the top of the script sets epochs, num_steps, dataset size, batch size, lr, init_scale_pA, vthresh and grad_clip. Any flag you pass overrides its preset value. Run `--help` to see all flags.

## Outputs

`train_classifier.py` writes three files per run to `runs/` (change the location with `--out-dir`):

- `<ts>_classifier.pt`: the model `state_dict`
- `<ts>_metrics.csv`: loss and accuracy per epoch
- `<ts>_config.json`: the resolved arguments. `debug_plot.py` reads this file to pick up `digits`, `num_steps` and `num_hidden`. Older checkpoints have no config file, so for those it infers the shapes from the weights.

Files are saved even when you stop a run with Ctrl-C. `runs/` is **gitignored**, so copy any checkpoint you want to keep somewhere deliberate.

## Gotchas

- **Only one `NiDAQClampLayer` can exist per process.** The C side keeps its task handles in globals. Call `.close()` before you create another one; the scripts already do this in `finally` blocks.
- **Proxy-spike thresholds depend on the backend.** The dummy passive cell only crosses about -55 mV, while the real rig uses -30 mV. Pass `--vthresh-mV` explicitly if you change backend by hand.
- **Rig time adds up.** Each sample is a real-time recording, so training takes roughly `epochs × train_size × num_steps × 0.1 ms` of cell time, plus Python overhead. The script prints this estimate as `[budget]`.
- **`max_abs_pA` (500 pA) is a safety limit for the cell.** It is a fixed buffer, not a learnable parameter, and the bottleneck output is tanh-squashed to it. Don't raise it without thinking about the cell.
- **`scalefactor_in` / `scalefactor_out` are set by the wiring** (amplifier gain), not by code style. See [AGENTS.md](../AGENTS.md).
- **`grad_mode`:** the classifier uses `surrogate` so the encoder can learn through the cell. `detach` trains only the layers after the DAQ.

## File map

| File | Role |
|---|---|
| `ni_torch_layer.py` | `NiDAQClampLayer` + autograd function. Loads `ni_interface/ni_torch.py` (real) or `ni_torch_dummy.py`. |
| `classifier_model.py` | `SNN_DAQ_Classifier`, `make_mnist_subset`, `evaluate` |
| `train_classifier.py` | Training/eval entry point, dummy or real |
| `debug_plot.py` | I/V diagnostic figure |
| `utils_snn.py` | `sLIFin` proxy neuron, `VanRossum` / `EMD` spike losses, `fit_proxy()` loop |
| `fit_proxy.py` | Proxy-fitting entry point |
| `demo_torch_dummy.py` | Minimal layer demo |
| `tests/test_layer_shapes.py` | pytest suite for the layer (dummy backend) |
