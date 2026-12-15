# snn-nidaq: PyTorch / snnTorch in the loop with a real cell

This folder puts a living neuron (or a dummy stand-in) inside a PyTorch autograd graph. It has three parts:

- **`NiDAQClampLayer`** ([ni_torch_layer.py](ni_torch_layer.py)) is an `nn.Module`. It sends a current trace `I(t)` (pA) to the cell through the NI-DAQ and returns `ClampOut(V, spikes, baseline)`: the raw membrane V (volts), the detected spike onsets, and the resting V before each trial.
- **MNIST "cell-as-bottleneck" classifier** ([classifier_model.py](classifier_model.py), [train_classifier.py](train_classifier.py)): an SNN encoder squeezes each image into a single current trace, the cell responds, and a small head classifies the response.
- **Fully spiking comparison** ([spiking_model.py](spiking_model.py), [compare_on_cell.py](compare_on_cell.py)): the version to use on the next cell. Every connection carries spikes, the cell gets synaptic currents, and the script tests whether learning goes through the living neuron. See [below](#does-the-living-neuron-matter).
- **Proxy fitting** ([fit_proxy.py](fit_proxy.py), [utils_snn.py](utils_snn.py)) trains a differentiable spiking model (`sLIFin`) to reproduce a target neuron's spike timing.

The classifier in `train_classifier.py` (2026-12-11 runs):

```
image (784)
  -> rate-encode at 1 ms steps -> Linear(784, H) -> snn.Synaptic LIF (fixed decays)
  -> Linear(H, 1) -> bias_pA + gain_pA * z -> tanh rail, +max_abs_pA / -neg_abs_pA   <-- 1-channel bottleneck (pA)
  -> zero-order hold to the 0.1 ms DAQ step
  -> NiDAQClampLayer (real or dummy cell)                              <-- raw V, spike onsets, baseline
  -> 10 time bins x log1p(spike count)                                 <-- the cell's spikes only
  -> Linear(10, 32) -> ReLU -> Linear(32, classes)
```

**The readout sees only the cell's spikes** (`--readout spikes`, the default since 2026-12-11), as a downstream neuron would. `--readout both` adds the mean V per bin (the earlier model) and `--readout voltage` uses V alone. With V in the readout, 3 digits stayed at 97-100% while cell 1 was dying (rest went from -77 to -43 mV, and it spiked in only 9-50% of trials per epoch): subthreshold DC levels alone carry 3 classes.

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
| `twin` (default) | measured V and spikes | through `CellTwin` ([cell_twin.py](cell_twin.py)): a passive RC model for V and a soft f-I curve for spikes, parameterized from the calibration and refitted every epoch (see below) |
| `surrogate` | measured | identity `dV/dI = 1`; spikes get no gradient |
| `detach` | measured | none (only the head trains) |

On the dummy, the twin and identity modes reach similar test accuracy (~95%), but the twin drives the training loss down much faster (0.02 vs 0.26 after 6 epochs). `detach` plateaus near 70%.

**The twin's spike path** is `rate = slope * s * softrect((I_s - rheobase) / s)`, where `I_s` is the current low-passed with `tau_spk_ms`.
- **The fast filter.** `tau_spk_ms` is separate from (and much shorter than) the membrane tau, because real cells fire their first spike 10–40 ms into a step, long before the membrane has charged. On the 2026-12-11 rig trials, filtering with tau_m (~30 ms) made the twin predict half the measured spikes; a fitted `tau_spk` of 2–7 ms brought that to ~1.0.
- **softrect.** It is used instead of softplus because its slope below rheobase decays as 1/x² rather than exponentially: a class sitting 200 pA below rheobase still gets a gradient and can be pulled out of silence.
- **soft_pA.** It is a surrogate width (30 pA), not a measured property, and is never fitted.
- **Refitting.** The calibration fits `fI_slope_Hz_per_pA` and `tau_spk_ms`; training refits them every epoch to the recorded trials (`--twin-refit`, default on). Rheobase stays at the calibrated value, since the training currents cluster at a few class levels and don't pin it down.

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
| `calibrate_cell.py` | optional | Current-step protocol giving R_in, tau, rheobase, f-I, the f-I peak (rail), the spike detector and the twin's spike fit as `runs/<ts>_cell.json`. `--from-traces` re-analyses a saved protocol without a cell. | `python calibrate_cell.py --backend real` |
| `train_classifier.py` | optional | Train or evaluate the MNIST classifier | `python train_classifier.py [--backend real --cell ...]` |
| `compare_on_cell.py` | optional | Train fully spiking networks from scratch and compare them on one cell | `python compare_on_cell.py [--backend real --cell ...]` |
| `debug_plot.py` | optional | Plot the image, `I(t)` and raw `V(t)` for one sample per class | `python debug_plot.py --init-from runs/<ts>_best.pt` |
| `fit_proxy.py` | optional | Fit the `sLIFin` proxy to a brian2 LIF, the dummy or the real cell | `python fit_proxy.py [--use-daq [--use-dummy]]` |

## Recommended workflow

1. **Smoke test** after any change to the layer or its backends:
   ```bash
   pytest tests/
   ```
2. **Train offline** on the dummy (a few seconds per epoch). By default the dummy LIF is shaped like a typical rig cell, [cells/typical_700MOhm.json](cells/typical_700MOhm.json): 709 MΩ, tau 30 ms, rheobase 62.5 pA, and f-I set through the refractory period. It has no depolarization block. Training then uses that cell's operating point (bias 62.5 pA, rail +250/−35 pA), so the weights transfer to the rig. `--cell none --no-dummy-from-cell` gives back the old 150 MΩ LIF.
   ```bash
   python train_classifier.py --digits 0 1 7 --epochs 20 --out-dir runs/pre700_3d
   python train_classifier.py --digits 0 1 3 7 9 --epochs 20 --num-steps 2000 --out-dir runs/pre700_5d_200ms
   ```
   - **3 digits:** about 98% on the 700 MΩ dummy.
   - **5 digits:** about 70% at 100 ms and up to 79% at 200 ms.
   - **Silent classes limit 5 digits:** most seeds end with two silent digits, and the `[cell]` line warns about it. Pick the seed that keeps only one.
   - **Parallel runs:** give each its own `--out-dir` (they share a timestamp), and set `OMP_NUM_THREADS` (e.g. 2–4). Six runs at the default 16 threads each slowed every run about 25×.
3. **Calibrate the cell** on the rig. This takes ~5 s of cell time and steps -50 to +300 pA (change the range with `--i-min/--i-max`):
   ```bash
   python calibrate_cell.py --backend real
   ```
   Check the figure (`runs/<ts>_cell.png`).
   - **What the JSON sets:**
     - the twin;
     - the operating point: bias = rheobase, positive rail = `rail_pA`, the f-I peak;
     - the spike detector (`spike_detect_mV`, 35% of the way from AP threshold to peak).
   - **The rail** comes from the spikes counted in the first `--window-ms` (100) of each step: the step with the most spikes, the lowest such step on a tie. Above that current the cell starts to go into depolarization block, and spike counts fall.
   - **Older calibrations** (before 2026-12-12) can be re-analysed without the cell: `python calibrate_cell.py --from-traces runs/<ts>_cell_traces.npz` writes `<ts>_cell_reanalysed.json`. The old analysis took the AP peak 2 ms after a −20 mV crossing, and it counted noise on the depolarization-block plateau as spikes. That gave peaks of −14 mV instead of +34 and inflated the f-I at high current.
4. **Dry run on the rig**, which checks wiring and the V trace without training:
   ```bash
   python debug_plot.py --backend real --cell runs/<ts>_cell.json --init-from runs/<ts>_best.pt
   python train_classifier.py --backend real --cell runs/<ts>_cell.json --no-train --init-from runs/<ts>_best.pt
   ```
5. **Train on the rig**, warm-started from the offline weights:
   ```bash
   python train_classifier.py --backend real --cell runs/<ts>_cell.json --init-from runs/pre700_3d/<ts>_best.pt
   # 5 digits, 200 ms trials: ~43 s of wall time per epoch, so 20 epochs is ~14 min of the cell
   python train_classifier.py --backend real --cell runs/<ts>_cell.json --digits 0 1 3 7 9 \
       --num-steps 2000 --epochs 20 --init-from runs/pre700_5d_200ms/<ts>_best.pt
   ```
   - **What gets re-fitted:** the operating point is not stored in checkpoints, so the model is re-centred on this cell's rheobase, f-I peak and R. The twin is refitted to this cell every epoch.
   - **Why warm-start:** with the rig preset (batch 1, 60 samples), training from scratch stalls around 70% on the dummy.
   - **What to expect** (rig preset, on a dummy shaped like cell 2 after rundown at 561 MΩ, starting from the 700 MΩ warm starts; mean of the last 10 epochs):
     - 3 digits: 96%, against 93% with replay and refit off.
     - 5 digits: 70% at 100 ms, 84% at 200 ms.

     The dummy has no noise or rundown, so it doesn't show the head lag seen on cell 2. The case for replay rests on the real recorded trials (79% → 93% offline).

Settings resolve as: CLI flag, then the checkpoint's config (for model shape), then the cell JSON, then `PRESETS[backend]` in [common.py](common.py), then defaults. Run any script with `--help` to see all flags.

## Does the living neuron matter?

`train_classifier.py` can't answer this. Its 3-digit rig run started from an encoder that was already about 97% accurate on a model of the cell, and the encoder was no better afterwards. Its current was also a weighted sum of the hidden units' membrane voltages, so the network's spikes never reached the cell, and some digits arrived as a 500 Hz square wave.

`compare_on_cell.py` starts from an untrained, fully spiking network:

```
image -> Poisson spikes (up to 100 Hz per pixel)
  -> 64 LIF units, 80% excitatory / 20% inhibitory
  -> each unit spike adds a postsynaptic current (rise/decay 0.5/5 ms exc, 1/10 ms inh; peak <= 60 pA)
  -> tanh rail -> the cell -> spikes
  -> delayed synapses -> 32 LIF units -> one output LIF unit per digit; the one that fires most is the answer
```

There is no holding current. `SpikingClassifier.tune_` scales the random network so that its units fire at about 35 Hz and the cell spikes 1-2 times per trial. It uses images only, no labels.

Three networks start as copies of the same random network:

| Network | Training | What comparing it with `neuron` shows |
|---|---|---|
| `neuron` | through the cell | |
| `decoder` | same images and input spikes, but only the decoder learns | whether learning goes through the cell |
| `model` | beforehand, on an LIF built from the calibration; only tested on the cell | whether the living neuron adds anything beyond that model |

```bash
python compare_on_cell.py                                      # rehearsal on the dummy, ~3 min
python calibrate_cell.py --backend real                        # ~5 s
python compare_on_cell.py --backend real --cell runs/<ts>_cell.json --trials 20 --n-final 5   # wiring check
python compare_on_cell.py --backend real --cell runs/<ts>_cell.json                           # ~12 min of the cell
```

- **Order on the cell:** `neuron` and `decoder` batches alternate, so rundown affects both equally. Then all three take a final test on 150 new images. Last, 30 of the currents are repeated 5 times, to measure how often the cell agrees with itself.
- **Stopping early:** Ctrl-C goes straight to the final test, and a second Ctrl-C saves and stops. `--max-cell-min` (30) also leaves time for the final test.
- **Output:** `runs/<ts>_compare_*`, with accuracies, paired differences and 95% intervals over images in `_summary.json` and `_summary.png`. `_traces.npz` adds `arm`, `phase`, `item` and the network's own spikes (`unit_spikes`).

Dummy results (3 digits, 1500 trials per network). The stand-in is always the 709 MΩ typical cell; the "living" cell is another LIF that differs from it:

| "Living" cell | Starts | `neuron` | `decoder` | `model` |
|---|---|---|---|---|
| Cell 2 after rundown (561 MΩ) | 5 | 84-95% | 39-49% | 84-93% |
| Fires twice as fast, rheobase 40 pA | 3 | 93-97% | 39-45% | 72-93% |
| 1100 MΩ, rheobase 35 pA | 3 | 89-96% | 42-43% | 63-67% |
| 350 MΩ, rheobase 125 pA | 3 | 89-93% | 37-40% | 61-66% |
| Fires half as fast, rheobase 100 pA | 3 | 89-94% | 43-47% | 36-42% |

Training through the cell works for every cell. A network trained on a model transfers only if the model is close enough. These "living" cells are still LIFs with no noise or rundown, so how a real neuron compares with a model fitted to it is open: that is what the rig run measures.

`neuron` is not warm-started: it begins at chance, and every one of its training trials is a recording from the cell. Only the gradient comes from a model (the cell's twin, refitted to the cell's own trials every 60 trials), because a living cell can't be differentiated. `model` is a separate control network.

**5 digits** (`--arms neuron decoder --digits 0 1 3 7 9 --trials 3000`, about 23 min of the cell): 66%, 76% and 52% from three starts on the rundown cell, against 29-31% for `decoder`; chance is 20%. Most of the errors are one or two digits the network never gets right.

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
- **The current rails are a safety limit for the cell.** They are fixed tanh limits, not learnable: `+max_abs_pA` for depolarizing current and `-neg_abs_pA` for hyperpolarizing current. The `[drive]` line at startup prints both, with where each value came from. With a spikes readout and a calibrated cell (`--scale-to-cell`, the default):
  - **Positive rail = the cell's f-I peak** (`rail_pA` from the calibration, about 225–250 pA on the 2026-12-11 cells). On 5 digits, the network pushed a class to 250–260 pA, past the peak, and got fewer spikes. The twin's f-I keeps rising there, so its gradient pushed further into block.
  - **Negative rail = `--neg-mV` / R** (25 mV, so about 36 pA at 700 MΩ). A silent class needs only a little hyperpolarization. Cell 1 died after about 21 min of unscaled −350 pA on 618 MΩ, which drove it passively toward −230 mV.
  - **The gain is not scaled.** The classes are coded by spike count, which follows the f-I curve, not R.

  With `--readout both/voltage`, gain and rails are instead scaled by `R_trained / R_cell`, so the cell sees the voltage swings the weights were trained on. Values given on the command line are never changed. A cell JSON without `rail_pA` (calibrated before 2026-12-12) falls back to R-scaling and prints a warning. Before 2026-12-11, `max_abs_pA` was stored in the checkpoint weights and silently overrode `--max-abs-pA` on warm-starts. That is fixed, and old checkpoints load fine.
- **Head replay (`--replay`, default on).** Every training trial's spike features stay in a buffer (the last `--replay-window` = 3 epochs of training trials, never test trials). The head takes `--replay-steps` (4) extra steps on them after each cell trial, plus `--replay-epoch-steps` (200) before each test pass, at `--head-lr` (1e-3). This costs no cell time.
  - **Why:** on cell 2 the recorded spikes held 97% of the 3-digit information, but the network averaged 79%: at batch size 1 the head couldn't keep up with the encoder. Refitting a head on the last 3 epochs of those recorded trials gave 93% (5 digits: 51% → 59%).
  - **On the 150 MΩ dummy,** replay plus refit took 3 digits from 94% to 98% and 5 digits from 58% to 76%.
  - `--no-replay` gives back the old single optimizer.
- **The `[cell]` lines each epoch** show the mean spikes per digit and warn when:
  - two or more digits are silent, which a spikes-only readout cannot tell apart;
  - the spike count falls with current, a sign that the cell has run down into depolarization block below the rail.

  They are warnings only: the rail never changes mid-run. Lower `--max-abs-pA` on the next run if needed.
- **`--rail-penalty` (default 1.0) keeps the drive off the rail.** Without it, the encoder pushes whole classes deep into the tanh limit, where tanh' ≈ 0.001 and the encoder stops getting gradient, so classes stuck on the same rail never separate. On 5 digits, 7 and 9 merged and accuracy plateaued at 78%; with the penalty it reached 86%, and 10 digits went from 59% to 64%. The penalty is zero while `|I| ≤ 0.76 × max_abs_pA`, so it also lowers the current the cell sees. λ=5 did worse than 1. Set it to 0 to get the old behaviour.
- `--i-penalty` (an L2 penalty on drive away from the operating point, default off) is a blunter tool: ≥0.02 cut 3-digit accuracy to ~65%.
- **`scalefactor_in` / `scalefactor_out` are set by the wiring** (amplifier gain), not by code style. See [AGENTS.md](../AGENTS.md).
- **Units at the API:** pA in, membrane volts out. The C `step_clamp` takes amps; `ni_torch.py` converts.

## File map

| File | Role |
|---|---|
| `ni_torch_layer.py` | `NiDAQClampLayer`, `ClampOut`, `detect_spikes`. Loads `ni_interface/ni_torch.py` (real) or `ni_torch_dummy.py` (spiking LIF). |
| `cell_twin.py` | `CellTwin`: the differentiable cell model for `grad_mode="twin"`; `fit_spike_model` |
| `replay.py` | `TrialBuffer`, head replay, the per-epoch `[cell]` report |
| `cells/typical_700MOhm.json` | A typical rig cell (cell 2 of 2026-12-11), default `--cell` for the dummy |
| `classifier_model.py` | `SNN_DAQ_Classifier`, `make_mnist_subset`, `evaluate` |
| `common.py` | Presets, shared CLI flags, clamp/model builders, checkpoint and cell-JSON I/O |
| `train_classifier.py` | Training/eval entry point, dummy or real |
| `spiking_model.py` | `SpikingClassifier`, `SpikingDecoder`: spikes at every connection, synaptic currents |
| `compare_on_cell.py` | Trains and compares the `neuron`, `decoder` and `model` networks on one cell |
| `figures/` | SVG figures of the 2026-12-11 recordings, their captions, and the script that makes them |
| `calibrate_cell.py` | Current-step calibration that writes the cell JSON |
| `debug_plot.py` | I/V diagnostic figure |
| `utils_snn.py` | `sLIFin` proxy neuron, `VanRossum` / `EMD` spike losses, `fit_proxy()` loop |
| `fit_proxy.py` | Proxy-fitting entry point |
| `demo_torch_dummy.py` | Minimal layer demo |
| `tests/` | pytest suite (dummy backend only) |
