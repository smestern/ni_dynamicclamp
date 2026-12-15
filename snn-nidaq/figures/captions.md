# Captions

Data: one patched neuron, recorded 2026-12-11. Regenerate with `python figures/make_pitch_figures.py`.

**Figure 1. A living neuron inside an artificial network.** A spiking network turns an image of a handwritten digit into a 100 ms current. The current is injected into a patched neuron, and a small decoder names the digit from the neuron's spikes alone. During training, the forward pass runs through the living cell, and the gradients come from a differentiable model of it. The image, current and voltage are from one recorded trial; the neuron's shape is schematic. In these runs the current was a weighted sum of the network units' membrane voltages, not of their spikes.

**Figure 2. What the neuron does for each digit.** Top: the injected current in one trial (grey, as sent, updated every 1 ms; black, 4 ms average). Middle: the membrane voltage in that trial. Bottom: spikes in all 100 test trials per digit from the last 10 training epochs (10 images, shown once per epoch).

**Figure 3. Swapping the neuron for a model of it.** (a) Voltage responses to 5 of the 15 current steps in the calibration. They set the parameters of an integrate-and-fire model. (b) One trial: the same recorded current given to the neuron (live) and to the model (offline), then read by the same decoder. (c) Three-digit accuracy over 300 trials (30 images, 10 presentations each). Overall scores match, but the neuron misses 1s and the model misses 0s. (d) How often two responses get the same answer. Neuron vs itself: the same image in different epochs, when the currents also differed slightly. Neuron vs model: identical currents. Bars show means and lines show 95% bootstrap intervals over images. (e) Accuracy on five digits (500 trials, 50 images), from a later run on the same cell. The decoder was trained on the living neuron's spikes.

**Figure 4. Training on the rig.** (a) Accuracy on 30 (three digits) or 50 (five digits) test images after each epoch; open circles, before training on the rig. Both networks had already been trained on a simulated neuron. (b) Mean current sent for each digit, 20 to 100 ms after onset. The currents end close to where they began.

**Combined figure.** Panel a is Figure 1, panel b is Figure 2, and panels c to g are Figure 3a to 3e.
