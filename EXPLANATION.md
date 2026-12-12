# What your Hodgkin-Huxley project does, and where neural networks fit

## The one-paragraph version

You simulated one patch of nerve-cell membrane. The membrane acts like a capacitor (it stores charge, which shows up as a voltage V) with three kinds of leaky pores in it: sodium channels, potassium channels, and a constant "leak". Each channel's openness depends on V, and V depends on how much current flows through the channels. You wrote that feedback loop as four differential equations, then stepped them forward in time 0.01 ms at a time. When you push enough current in, the loop runs away: sodium channels open, V shoots up to about +40 mV, then sodium channels shut and potassium channels open, pulling V back down. That spike is an **action potential**, the basic signal neurons use to communicate.

---

## 1. The biology the code represents

| Code | Biology |
|---|---|
| `V` | Membrane potential: voltage inside the cell minus outside. Rest is about -65 mV. |
| `C = 1` | The lipid membrane is an insulator between two conductors (salt water), so it is a capacitor, 1 µF per cm². |
| `E_Na = 50` | Sodium is concentrated outside the cell. If only sodium could flow, V would settle at +50 mV. |
| `E_K = -77` | Potassium is concentrated inside. If only potassium could flow, V would settle at -77 mV. |
| `E_L = -54.4` | Everything else (mostly chloride), lumped together. |
| `g_Na = 120`, `g_K = 36`, `g_L = 0.3` | How many channels of each type there are, as maximum conductance per cm² when all are open. |
| `m` | Fraction of sodium channel "activation gates" open. Fast (opens within ~0.1–0.5 ms). |
| `h` | Fraction of sodium "inactivation gates" *not* blocking. Slow; closes when V is high. |
| `n` | Fraction of potassium gates open. Slow (several ms). |
| `I_in` | Current you inject through an electrode, as an experimenter would. |

A sodium channel needs three `m` gates open and its `h` gate not blocking, which is why the code has `m^3 * h`. A potassium channel needs four `n` gates, hence `n^4`. Hodgkin and Huxley chose these powers to fit their measurements.

## 2. What happens during one spike

Look at [fig2_spike_anatomy.png](fig2_spike_anatomy.png) (corrected model, step input).

1. **Rest (before 5 ms).** All currents balance at -65 mV. A few sodium and potassium channels are open, the net current is zero.
2. **Depolarisation.** The step current pushes V up. Because `m` responds fast and `m^3` grows steeply with V, more sodium channels open.
3. **Threshold and upstroke.** Above roughly -55 mV, sodium inflow raises V, which opens more sodium channels, which raises V further. This positive feedback is the spike: V goes from about -55 to +40 mV in under 1 ms.
4. **Peak.** V approaches E_Na, so the sodium driving force `(V - E_Na)` shrinks, and meanwhile `h` (slow) has started closing the sodium channels.
5. **Repolarisation.** `n` (also slow) has now opened the potassium channels. Potassium flows out and drags V down.
6. **Undershoot.** `n` is still high when V gets back to rest, so V overshoots down to about -75 mV, close to E_K.
7. **Refractory period.** For several ms `h` is still low (sodium channels inactivated) and `n` is still high, so a second stimulus can't easily trigger another spike. That is why your 200 Hz sine only gets a spike every third cycle, and why 1 ms pulses every 10 ms only get every other one.

## 3. What your code does, line by line

1. **Set up time.** `dt = 0.01` ms, 50 ms total, 5,000 steps.
2. **Choose a stimulus** `I_in`: a sine, a constant, or a step.
3. **Set constants** to Hodgkin and Huxley's squid-axon values, shifted to the modern convention where rest is -65 mV (their 1952 paper used rest = 0 and the opposite sign).
4. **Loop over time.** At each step:
   - compute the six rate constants `alpha` and `beta` from the current V;
   - nudge each gate toward its preferred value at this V;
   - compute the three ionic currents from conductance × gate × driving force;
   - add up the currents and nudge V by `dt × (net current)/C`;
   - store V, m, h, n.
5. **Plot** V and the gates against time.

The "nudge by slope × dt" method is called **forward Euler**. It is the simplest way to solve differential equations numerically. [MATH.md](MATH.md) covers why it works here and when it breaks.

### What went wrong in the original

The current sign is flipped (details and plots in [GUIDE.md](GUIDE.md#6-bugs-in-the-original-script)). A positive stimulus made the cell *more* negative. With your default sinusoid you still see spikes, because a sine has negative half-cycles too, which (with the flipped sign) push V up. With the constant input the original fires nothing at all, and with the step input it fires only after the step ends, by rebound. The corrected file fixes this and four smaller issues.

## 4. Is this a neural network?

**No, and it is worth being clear about that in your write-up.** The Hodgkin-Huxley model is a *biophysical* model of **one** neuron. There are no connections between neurons, no weights, no training data and no learning. Nothing in your script is an artificial neural network (ANN).

But the two are closely related, and you can explain the link in three steps.

### 4.1 An artificial neuron is a drastic simplification of this one

An ANN neuron computes

$$y = f\Big(\sum_i w_i x_i + b\Big)$$

- the weighted sum $\sum w_i x_i$ plays the role of the **total input current** `I_in` arriving at your membrane from other neurons;
- the activation function $f$ plays the role of the **firing rate** the neuron produces in response.

You can measure that second part directly from your model: feed in constant currents of different sizes and count spikes. That is the **f–I curve** in [fig4_fI_curve.png](fig4_fI_curve.png). It is zero below about 6.3 µA/cm², jumps to about 55 Hz, rises to about 125 Hz, then drops to zero above about 63 µA/cm² when the cell is stuck depolarised. A ReLU or sigmoid in deep learning is a smoothed, idealised version of the rising part of this curve. So the honest statement is: *the activation function of an ANN is an abstraction of the input–output curve of a neuron like the one you simulated.*

### 4.2 There is a ladder of neuron models between HH and ANNs

| Model | Variables per neuron | What it keeps | Typical use |
|---|---|---|---|
| **Hodgkin-Huxley** (yours) | 4 (V, m, h, n) | real ion channels, spike shape | single-cell biophysics, drug and disease effects |
| **Morris-Lecar**, **FitzHugh-Nagumo** | 2 | excitability, threshold, oscillation | understanding the dynamics mathematically |
| **Izhikevich** | 2 | many firing patterns, cheap | large brain simulations |
| **Leaky integrate-and-fire (LIF)** | 1 (V) | integration, threshold, reset; spike shape discarded | spiking neural networks, neuromorphic chips |
| **Rate neuron / ANN unit** | 0 (just an output number) | input–output curve only; no time, no spikes | deep learning |

Each step down throws away detail to gain speed and analysability. Your model is at the top: most accurate, most expensive.

### 4.3 Spiking neural networks (SNNs) are where HH-style neurons are actually networked

An **SNN** connects many spiking neurons: each neuron's spikes become input current pulses to others through **synapses** with weights. Training them is an active research area (surrogate-gradient backpropagation, spike-timing-dependent plasticity, conversion from trained ANNs). Most SNNs use LIF neurons for speed, but simulators like **NEURON**, **Brian2** and **NEST** can network full HH neurons too. Neuromorphic hardware such as Intel's Loihi and IBM's TrueNorth runs LIF-style SNNs at very low power.

To turn your project into a small network you would:

1. make `V, m, h, n` vectors (one entry per neuron);
2. add a weight matrix `W`, where `W(j,i)` is the strength of the synapse from neuron i to neuron j;
3. each time neuron i spikes, add a short current pulse scaled by `W(:,i)` to the inputs of the others.

### 4.4 Where machine learning and HH meet in practice

- **Fitting HH parameters to recordings.** Given a measured voltage trace, find `g_Na`, `g_K`, etc. Classic approach: least squares or evolutionary algorithms. Newer approach: train a neural network to map traces straight to parameters (simulation-based inference, e.g. the `sbi` toolbox).
- **Neural-network surrogates.** Train an ANN (or an LSTM) to imitate HH output thousands of times faster, for use in large simulations.
- **Physics-informed neural networks (PINNs).** A network learns V(t) while being penalised for violating the HH equations.
- **Disease modelling.** As your introduction says, channel mutations (for example in sodium channels in some epilepsies) can be modelled by changing `g_Na` or shifting the `alpha`/`beta` curves, then seeing how firing changes.

## 5. How to describe the project accurately

Some suggested changes to the write-up:

- "Implemented in MATLAB" is fine. Add: "verified the resting state, single-spike response, repetitive firing threshold (~6.3 µA/cm²) and depolarisation block (~63 µA/cm²)" if you run those experiments.
- "Customizable input current" is accurate, but mention the sign convention: positive current depolarises.
- "Total Steps: calculated from time step and duration" is fine; say 5,001 points including t = 0.
- "You will observe progress in the command window" is not true of the original; the corrected script prints spike counts.
- Don't call it a neural network. "Single-compartment biophysical neuron model" is the right term. If you want an ML angle, the f–I curve as an activation function (section 4.1) or extending it into a small spiking network (4.3) are the honest ways to make that link.
