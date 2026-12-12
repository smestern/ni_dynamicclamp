# snn-nidaq: PyTorch / snnTorch in the loop with a real cell

This folder puts a living neuron (or a dummy stand-in) inside a PyTorch autograd graph. It has three parts:

- **`NiDAQClampLayer`** ([ni_torch_layer.py](ni_torch_layer.py)) is an `nn.Module`. It sends a current trace `I(t)` (pA) to the cell through the NI-DAQ and returns `ClampOut(V, spikes, baseline)`: the raw membrane V (volts), the detected spike onsets, and the resting V before each trial.
- **MNIST "cell-as-bottleneck" classifier** ([classifier_model.py](classifier_model.py), [train_classifier.py](train_classifier.py)): an SNN encoder squeezes each image into a single current trace, the cell responds, and a small head classifies the response.
- **Proxy fitting** ([fit_proxy.py](fit_proxy.py), [utils_snn.py](utils_snn.py)) trains a differentiable spiking model (`sLIFin`) to reproduce a target neuron's spike timing.

```
image (784)
  -> rate-encode at 1 ms steps -> Linear(784, H) -> snn.Synaptic LIF (fixed decays)
  -> Linear(H, 1) -> bias_pA + gain_pA * z -> ±max_abs_pA * tanh(...)   <-- 1-channel bottleneck (pA)
  -> zero-order hold to the 0.1 ms DAQ step
  -> NiDAQClampLayer (real or dummy cell)                              <-- raw V, spike onsets, baseline
  -> 10 time bins x [mean(V - baseline) / 10 mV, log1p(spike count)]
  -> Linear(20, 32) -> ReLU -> Linear(32, classes)
```

## How the layer talks to the cell

**Trial protocol.** Each forward pass records the B batch columns back to back in one `run_step_loop` call:

```
[settle 0 pA][I_0][settle][I_1] ... [settle][I_{B-1}][1 ms 0 pA tail]
```

- The settle window (`--settle-ms`, default 50 ms) lets the cell return to rest. Its last 10 ms are averaged into `baseline`, and the readout subtracts it, which absorbs slow drift in a real cell.
- The 0 pA tail means the cell is **not** held at the last trial's current while Python runs the backward pass.

**Spikes.** The layer never turns on the C proxy-spike latch (that stays for Brian2). Spikes are onsets on the raw trace: upward crossings of `--spike-thresh-mV` (default -20 mV, or `spike_detect_mV` from the calibration), at most one per 2 ms.

**Gradient modes** (`--grad-mode`, because the DAQ step itself is not differentiable):

| mode | forward | backward |
|---|---|---|
| `twin` (default) | measured V and spikes | through `CellTwin` ([cell_twin.py](cell_twin.py)), a passive RC model with a soft f-I curve, parameterized from the calibration |
| `surrogate` | measured | identity `dV/dI = 1`; spikes get no gradient |
| `detach` | measured | none (only the head trains) |

On the dummy, the twin and identity modes reach similar test accuracy (~95%), but the twin drives the training loss down much faster (0.02 vs 0.26 after 6 epochs). `detach` plateaus near 70%.

## Setup

- Python packages: `torch`, `torchvision`, `snntorch`, `numpy` and `matplotlib`. You also need `POT` (imported as `ot`, used by `utils_snn.EMD`) and `brian2`, which the offline target in `fit_proxy.py` uses through `ni_interface/lif_tester.py`.
- **Real rig only:** build the shared library with `cd ../ni_interface && bash compile_cpp`, which produces `ni_interface/libni.so`. The rig also needs an NI card, `libnidaqmx` and a real-time kernel (see the [top-level readme](../readme.md)). If `libni.so` is missing, the layer **falls back to the dummy backend with a `RuntimeWarning`**, so watch for the `[daq] backend=...` line at startup.
- MNIST downloads automatically to `<repo>/data/mnist` the first time you run anything.

Run every command below from inside `snn-nidaq/`.

## What to run when

| Script | Hardware? | Purpose | Typical command |
|---|---|---|---|
| `tests/` | no | Layer contract, spike detection, model, calibration analysis | `pytest tests/` |
| `demo_torch_dummy.py` | no | Smallest example of the layer in a training loop | `python demo_torch_dummy.py` |
| `calibrate_cell.py` | optional | Current-step protocol giving R_in, tau, rheobase, f-I and AP threshold as `runs/<ts>_cell.json` | `python calibrate_cell.py --backend real` |
| `train_classifier.py` | optional | Train or evaluate the MNIST classifier | `python train_classifier.py [--backend real --cell ...]` |
| `debug_plot.py` | optional | Plot the image, `I(t)` and raw `V(t)` for one sample per class | `python debug_plot.py --init-from runs/<ts>_best.pt` |
| `fit_proxy.py` | optional | Fit the `sLIFin` proxy to a brian2 LIF, the dummy or the real cell | `python fit_proxy.py [--use-daq [--use-dummy]]` |

## Recommended workflow

1. **Smoke test** after any change to the layer or its backends:
   ```bash
   pytest tests/
   ```
2. **Train offline** on the dummy (about 2 s per epoch, ~95% test accuracy on {0,1,7}):
   ```bash
   python train_classifier.py
   ```
3. **Calibrate the cell** on the rig. This takes ~5 s of cell time and steps -50 to +300 pA (change the range with `--i-min/--i-max`):
   ```bash
   python calibrate_cell.py --backend real
   ```
   Check the figure (`runs/<ts>_cell.png`). The JSON sets the twin, the bottleneck operating point (`bias_pA` = rheobase) and the spike threshold.
4. **Dry run on the rig**, which checks wiring and the V trace without training:
   ```bash
   python debug_plot.py --backend real --cell runs/<ts>_cell.json --init-from runs/<ts>_best.pt
   python train_classifier.py --backend real --cell runs/<ts>_cell.json --no-train --init-from runs/<ts>_best.pt
   ```
5. **Train on the rig**, warm-started from the offline weights:
   ```bash
   python train_classifier.py --backend real --cell runs/<ts>_cell.json --init-from runs/<ts>_best.pt
   ```
   The operating point is not stored in checkpoints, so a dummy-trained model is re-centred on the rig cell's rheobase. With the rig preset (batch 1, 60 samples), training from scratch stalls around 70% on the dummy; warm-starting reaches 93–97%.

Settings resolve as: CLI flag, then the checkpoint's config (for model shape), then the cell JSON, then `PRESETS[backend]` in [common.py](common.py), then defaults. Run any script with `--help` to see all flags.

## Outputs

`train_classifier.py` writes these files per run to `runs/` (change the location with `--out-dir`):

- `<ts>_classifier.pt`: `{"state_dict", "config"}` from the last epoch
- `<ts>_best.pt`: the same, from the epoch with the best test accuracy. **Use this one for `--init-from`.**
- `<ts>_metrics.csv`: loss, accuracy and wall time per epoch
- `<ts>_config.json`: the resolved arguments
- `<ts>_traces.npz`: raw data from every trial the cell saw, both training and test passes, one row per trial (on by default; `--no-save-traces` turns it off). Arrays: `V_mV`, `I_pA` and `spikes`, each `(N, T)`; then `baseline_mV`, `label`, `pred`, `epoch` (0 = the eval-only pass), `split` (0 = train, 1 = test), and `t_s` (seconds since the DAQ started); then `image` `(N, 784)`, plus `dt_ms`, `digits` and `config`. A 100 ms trial is about 9 KB before compression. The file is written at the end of the run, on Ctrl-C, or when the time cap stops training, but not if the process is killed outright.

`calibrate_cell.py` writes `<ts>_cell.json`, `<ts>_cell.png`, and `<ts>_cell_traces.npz` (`V_mV`, `spikes`, `baseline_mV`, `amps_pA`, one row per step).

```python
d = np.load("runs/<ts>_traces.npz")
test = d["split"] == 1
v = d["V_mV"][test & (d["epoch"] == d["epoch"].max())]   # last epoch's test trials
```

Files are saved even when you stop a run with Ctrl-C. `runs/` is **gitignored**. Checkpoints from before 2026-12-06 (LayerNorm/BatchNorm architecture) do not load into the current model.

## Gotchas

- **Only one `NiDAQClampLayer` can exist per process.** The C side keeps its task handles in globals. Call `.close()` before you create another one; the scripts already do this in `finally` blocks.
- **Rig time adds up.** Each sample costs `num_steps × 0.1 ms + settle_ms` of cell time (150 ms by default). At batch size 1, compute adds about 21 ms per sample, during which the cell sits at 0 pA. The rig preset (3 digits, 60 train + 30 test samples, 30 epochs) comes to about 15.5 s per epoch, or roughly 8 min in total. The script prints the plan as `[budget]`.
- **`--max-cell-min` (30 on the real backend, off on the dummy) caps the wall-clock time the cell is in the loop**, counted from the start of the DAQ. Training stops before any epoch that would pass the cap, or mid-epoch as a backstop, and the checkpoints are still saved. Calibration and dry runs are separate commands, so leave a few minutes of the cell's lifetime for them.
- **`max_abs_pA` (500 pA) is a safety limit for the cell.** It is a fixed tanh limit, not a learnable parameter. Tighten it with `--max-abs-pA` for delicate cells (350 pA matches 500 pA on 3 digits).
- **Scale the current to the cell's input resistance.** Dummy-trained weights assume the dummy's 150 MΩ. On a real cell, pass `--gain-pA` and `--max-abs-pA` multiplied by `150 / R_MOhm` from the calibration. The voltage swings then match what the head was trained on, and the cell gets no more current than it needs. On a 618 MΩ cell, the unscaled 350 pA model drove the membrane passively toward −230 mV; `--gain-pA 12 --max-abs-pA 85` keeps it near −105 mV, as on the dummy. Before 2026-12-11, `max_abs_pA` was stored in the checkpoint weights and silently overrode `--max-abs-pA` on warm-starts. That is fixed, and old checkpoints load fine.
- **`--rail-penalty` (default 1.0) keeps the drive off the rail.** Without it, the encoder pushes whole classes deep into the tanh limit, where tanh' ≈ 0.001 and the encoder stops getting gradient, so classes stuck on the same rail never separate. On 5 digits, 7 and 9 merged and accuracy plateaued at 78%; with the penalty it reached 86%, and 10 digits went from 59% to 64%. The penalty is zero while `|I| ≤ 0.76 × max_abs_pA`, so it also lowers the current the cell sees. λ=5 did worse than 1. Set it to 0 to get the old behaviour.
- `--i-penalty` (an L2 penalty on drive away from the operating point, default off) is a blunter tool: ≥0.02 cut 3-digit accuracy to ~65%.
- **`scalefactor_in` / `scalefactor_out` are set by the wiring** (amplifier gain), not by code style. See [AGENTS.md](../AGENTS.md).
- **Units at the API:** pA in, membrane volts out. The C `step_clamp` takes amps; `ni_torch.py` converts.

## File map

| File | Role |
|---|---|
| `ni_torch_layer.py` | `NiDAQClampLayer`, `ClampOut`, `detect_spikes`. Loads `ni_interface/ni_torch.py` (real) or `ni_torch_dummy.py` (spiking LIF). |
| `cell_twin.py` | `CellTwin`: the differentiable cell model for `grad_mode="twin"` |
| `classifier_model.py` | `SNN_DAQ_Classifier`, `make_mnist_subset`, `evaluate` |
| `common.py` | Presets, shared CLI flags, clamp/model builders, checkpoint and cell-JSON I/O |
| `train_classifier.py` | Training/eval entry point, dummy or real |
| `calibrate_cell.py` | Current-step calibration that writes the cell JSON |
| `debug_plot.py` | I/V diagnostic figure |
| `utils_snn.py` | `sLIFin` proxy neuron, `VanRossum` / `EMD` spike losses, `fit_proxy()` loop |
| `fit_proxy.py` | Proxy-fitting entry point |
| `demo_torch_dummy.py` | Minimal layer demo |
| `tests/` | pytest suite (dummy backend only) |
