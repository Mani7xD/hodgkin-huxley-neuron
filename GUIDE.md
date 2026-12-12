# Hodgkin-Huxley simulation: step-by-step

This guide gets the simulation running in MATLAB, lists the bugs in the original script, and gives a corrected script: [hodgkin_huxley.m](hodgkin_huxley.m).

> How this was checked: there is no MATLAB here, so the original script was ported line for line to Python ([hh_check.py](hh_check.py)) and run. All numbers and plots below come from that port. The MATLAB file itself has not been executed, so run it once and compare with the expected output in step 5.

---

## 1. Get MATLAB

1. Install MATLAB R2016b or newer, or use **MATLAB Online** (free with a MathWorks account, nothing to install).
2. No toolboxes are needed. The script uses only base MATLAB (`zeros`, `exp`, `plot`).

## 2. Create the file

1. In MATLAB, **Home > New Script**.
2. Paste the contents of [hodgkin_huxley.m](hodgkin_huxley.m) (the corrected version, not the original).
3. **Save As** `hodgkin_huxley.m`.
   - The file name must be a valid MATLAB identifier: letters, digits and underscores, starting with a letter. `Hodgkin Huxley Simulation.m` (with spaces) will not run, and `run Hodgkin Huxley Simulation` in the original instructions fails for the same reason.
4. Make sure the Current Folder panel shows the folder you saved into.

## 3. Run it

Either press **Run** (F5) in the Editor, or type in the Command Window:

```matlab
hodgkin_huxley
```

The original instructions say progress appears in the Command Window. The original script prints nothing; the corrected one prints the number of spikes and their times when it finishes.

## 4. Pick an input current

Change one line near the top:

```matlab
input_type = 'step';   % 'sine' | 'constant' | 'step' | 'pulses'
```

| `input_type` | Current (µA/cm²) | What to expect |
|---|---|---|
| `'step'` | 10 between 5 and 15 ms | one spike at about 6.9 ms |
| `'constant'` | 10 throughout | regular firing, 4 spikes in 50 ms (about 68 Hz) |
| `'sine'` | 10·sin(2π·0.2·t) | 4 spikes, one every third cycle |
| `'pulses'` | 20 for 1 ms every 10 ms | 3 spikes: every other pulse lands in the refractory period |

## 5. Expected output (default `'step'`)

```
Input: step, 1 spike(s)
Spike times (ms): 6.93
```

And one figure with three panels: V(t) with a single spike peaking near +40 mV and undershooting to about -75 mV; the gates m, h, n (m jumps up fast, h drops, n rises slowly); and the injected current.

If you get a spike at about 20.8 ms instead (after the step ends) you are running the original script: see bug 1 below.

## 6. Bugs in the original script

Ranked by how much they change the result. Plots: [fig1_original_vs_corrected.png](fig1_original_vs_corrected.png).

1. **The injected current has the wrong sign (real bug).**
   `I_total = I_Na + I_K + I_L + I_in(i)` followed by `V = V + dt/C * (-I_total)` subtracts the stimulus, so a positive current pushes V **down**. The correct equation is `C dV/dt = I_in - (I_Na + I_K + I_L)`.
   What this does to your three profiles, measured on the Python port:
   - **Constant 10:** original gives **no spikes**; V sinks to -87.7 mV. Corrected gives 4 spikes.
   - **Step 10 (5–15 ms):** original hyperpolarises during the step and fires one spike at 20.8 ms, *after* the current is switched off. That is a real phenomenon called anode-break excitation, but it is not what the code intended. Corrected fires at 6.9 ms, during the step.
   - **Sine:** both versions spike (3 vs 4 spikes) because a sine has both signs, so the bug just shifts which half-cycle triggers the spike. This is why the bug is easy to miss with the default sinusoid.

2. **`linspace` does not give a step of `dt`.**
   `linspace(0, 50, 5000)` has 4,999 gaps, so the spacing is 0.010002 ms, not 0.01. The loop integrates with `dt = 0.01`, so the simulated end time is 49.99 ms while the plot's axis says 50. Harmless here, but it gets worse as `num_steps` shrinks. Fix: `t_values = (0:num_steps-1) * dt`.

3. **The stored value is one step late.** `V_values(i)` is written *after* the update, so `V_values(1)` is V at t = 0.01 ms but is plotted at t = 0. The initial state is never stored. Fix: store the initial values at index 1 and loop to `num_steps-1`.

4. **`num_steps = t_end / dt` may not be an integer.** For 50/0.01 it happens to be exactly 5000, but for, say, `t_end = 0.3, dt = 0.1` it is 2.9999999999999996, and `zeros(1, num_steps)` errors. Fix: `round(t_end / dt)`.

5. **`alpha_m` and `alpha_n` are 0/0 at V = -40 and V = -55 mV exactly**, giving NaN, which then poisons every later step. It rarely happens with floating-point V, but it can. Fix: use the limits (1.0 and 0.1 /ms) at those points, as in `hh_rates` in the corrected file.

6. **Minor: mixed update order.** The original updates m, h, n first and then computes currents with the *new* gates and the *old* V. That is a valid variant (semi-implicit), not a bug. The corrected file computes everything from the same time point, which is textbook forward Euler and is easier to explain.

7. **Initial gates were rounded** (0.05, 0.6, 0.32). The exact resting values at -65 mV are 0.0529, 0.5961, 0.3177, and with those the cell sits still at -65 mV with no input (checked: drift under 0.2 mV over 50 ms). The corrected file computes them from the rate functions.

The sinusoid is 0.2 cycles per ms, which is **200 Hz**. That is fine, but much faster than the neuron can follow (it is refractory for several ms after each spike), so it spikes only on every third cycle. Try `0.02` (20 Hz) to see one spike per cycle.

## 7. Is dt = 0.01 ms safe?

Yes. Forward Euler on this model matches smaller steps closely up to about dt = 0.05 ms, rings at 0.07 ms, and blows up to infinity at 0.08 ms ([fig3_euler_step_size.png](fig3_euler_step_size.png)). 0.01 ms is a sensible choice. See [MATH.md](MATH.md#6-numerical-method-forward-euler) for why.

To compare with a high-accuracy solver, replace the loop with `ode45` (see MATH.md, section 6).

## 8. Experiments worth running

- **Find the threshold.** With `'constant'`, try amplitudes 2, 6, 6.5, 10, 50, 100. Steady repetitive firing starts at about 6.3 µA/cm²; below that you get at most one or two spikes then silence. Above about 63 the cell fires once and then goes silent (depolarisation block). The full curve is in [fig4_fI_curve.png](fig4_fI_curve.png).
- **Refractory period.** Use `'pulses'` and shorten the gap (`mod(t_values, 10)` → `mod(t_values, 5)`).
- **Block sodium channels** (what tetrodotoxin does): set `g_Na = 0`. No spikes at any current.
- **Block potassium channels** (TEA): set `g_K = 0`. V rises and stays up; the spike can't repolarise.

## 9. Running the Python check (optional)

```bash
pip install numpy
python hh_check.py
```

It runs both the original and corrected versions for the three inputs and prints spike counts.

## Files

- [hodgkin_huxley.m](hodgkin_huxley.m): corrected MATLAB script
- [hh_check.py](hh_check.py): Python port used to verify behaviour
- [EXPLANATION.md](EXPLANATION.md): what the script does and how neural networks relate to it
- [MATH.md](MATH.md): the equations
- Figures: [fig1](fig1_original_vs_corrected.png), [fig2](fig2_spike_anatomy.png), [fig3](fig3_euler_step_size.png), [fig4](fig4_fI_curve.png)
