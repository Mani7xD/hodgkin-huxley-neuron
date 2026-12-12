# The math behind the Hodgkin-Huxley simulation

The equations in the order the code uses them, with numbers computed from your parameters. Units throughout: voltage in mV, time in ms, current density in µA/cm², conductance in mS/cm², capacitance in µF/cm². These units are consistent: mS × mV = µA, and µA / µF = mV/ms.

---

## 1. The membrane is a circuit

The membrane is a capacitor $C$ in parallel with three conductances, each in series with a battery (its reversal potential $E$). Kirchhoff's current law says the current you inject must go either into charging the capacitor or out through the channels:

$$I_{\text{in}} = C\frac{dV}{dt} + I_{\text{Na}} + I_{\text{K}} + I_{\text{L}}$$

so

$$\boxed{C\,\frac{dV}{dt} = I_{\text{in}} - \big(I_{\text{Na}} + I_{\text{K}} + I_{\text{L}}\big)}$$

Sign convention: ionic currents are positive when positive charge flows **out**; $I_{\text{in}}$ is positive when it flows **in**. That is why $I_{\text{in}}$ and the ionic currents have opposite signs. The original script put $I_{\text{in}}$ inside the ionic sum, which is the sign bug (see [GUIDE.md](GUIDE.md#6-bugs-in-the-original-script)).

## 2. Each ionic current is Ohm's law

$$I_{\text{Na}} = \bar g_{\text{Na}}\, m^3 h\,(V - E_{\text{Na}}), \qquad I_{\text{K}} = \bar g_{\text{K}}\, n^4\,(V - E_{\text{K}}), \qquad I_{\text{L}} = g_{\text{L}}\,(V - E_{\text{L}})$$

- $\bar g$ is the conductance with every channel open; $m^3h$ and $n^4$ are the fractions open, so $\bar g_{\text{Na}} m^3 h$ is the actual conductance right now.
- $(V - E)$ is the **driving force**. At $V = E$ the current is zero whatever the conductance. Sodium current is negative (inward) whenever $V < 50$ mV; potassium current is positive (outward) whenever $V > -77$ mV.

Where the $E$ values come from: the **Nernst equation**

$$E_{\text{ion}} = \frac{RT}{zF}\ln\frac{[\text{ion}]_{\text{out}}}{[\text{ion}]_{\text{in}}}$$

with $RT/F \approx 25$ mV at room temperature. Sodium is about 10× more concentrated outside, giving a positive $E_{\text{Na}}$; potassium is about 20× more concentrated inside, giving a negative $E_{\text{K}}$. The code takes these as given constants.

## 3. Gating variables: first-order kinetics

Each gate $x \in \{m, h, n\}$ flips between closed and open. Closed gates open at rate $\alpha_x(V)$, open gates close at rate $\beta_x(V)$:

$$\frac{dx}{dt} = \alpha_x(V)\,(1 - x) - \beta_x(V)\,x$$

This is exactly what the code's `m = m + dt * (alpha_m*(1-m) - beta_m*m)` computes. Rewriting it shows what it means:

$$\frac{dx}{dt} = \frac{x_\infty(V) - x}{\tau_x(V)}, \qquad x_\infty = \frac{\alpha_x}{\alpha_x + \beta_x}, \qquad \tau_x = \frac{1}{\alpha_x + \beta_x}$$

At a fixed voltage, $x$ relaxes exponentially toward $x_\infty$ with time constant $\tau_x$. All the interesting behaviour comes from $x_\infty$ and $\tau_x$ changing with $V$.

### The rate functions in your code

$$\alpha_m = \frac{0.1\,(V+40)}{1 - e^{-(V+40)/10}}, \qquad \beta_m = 4\,e^{-(V+65)/18}$$

$$\alpha_h = 0.07\,e^{-(V+65)/20}, \qquad \beta_h = \frac{1}{1 + e^{-(V+35)/10}}$$

$$\alpha_n = \frac{0.01\,(V+55)}{1 - e^{-(V+55)/10}}, \qquad \beta_n = 0.125\,e^{-(V+65)/80}$$

These are empirical fits Hodgkin and Huxley made to voltage-clamp data, shifted so rest is -65 mV.

### Their values at a few voltages (computed)

| V (mV) | $m_\infty$ | $\tau_m$ (ms) | $h_\infty$ | $\tau_h$ (ms) | $n_\infty$ | $\tau_n$ (ms) |
|---|---|---|---|---|---|---|
| -65 (rest) | 0.053 | 0.24 | 0.596 | 8.5 | 0.318 | 5.5 |
| -55 | 0.158 | 0.37 | 0.263 | 6.2 | 0.475 | 4.8 |
| -40 | 0.501 | 0.50 | 0.050 | 2.5 | 0.679 | 3.5 |
| 0 | 0.974 | 0.24 | 0.003 | 1.0 | 0.909 | 1.7 |
| +40 | 0.999 | 0.13 | 0.000 | 1.0 | 0.966 | 1.0 |

The whole spike follows from this table:
- $m$ is **10–30× faster** than $h$ and $n$. When V rises, sodium activation happens almost instantly while inactivation and potassium activation lag behind. That lag is the window in which the spike fires.
- $m_\infty$ rises and $h_\infty$ falls with V. High V opens sodium channels fast, then shuts them slowly.
- $n_\infty$ rises with V, slowly. Potassium arrives late and ends the spike.

### The 0/0 points

$\alpha_m$ is $0/0$ at $V = -40$ and $\alpha_n$ at $V = -55$. Using $\lim_{u\to 0} \frac{u}{1-e^{-u}} = 1$ (L'Hôpital):

$$\alpha_m(-40) = 0.1 \times 10 = 1.0, \qquad \alpha_n(-55) = 0.01 \times 10 = 0.1$$

The corrected script uses these values at exactly those voltages instead of producing NaN.

## 4. Resting state

At rest nothing changes, so every derivative is zero: $x = x_\infty(V_{\text{rest}})$ for each gate, and the net ionic current is zero. With the exact gate values at -65 mV:

| | Conductance | Current |
|---|---|---|
| Na | $120 \times 0.0529^3 \times 0.596 = 0.0106$ | $0.0106 \times (-65 - 50) = -1.22$ |
| K | $36 \times 0.3177^4 = 0.367$ | $0.367 \times (-65 + 77) = +4.40$ |
| Leak | $0.3$ | $0.3 \times (-65 + 54.4) = -3.18$ |
| **Sum** | | **≈ 0.000** |

So -65 mV really is the resting potential of these parameters (solving numerically gives -64.9997 mV). $E_{\text{L}} = -54.4$ was chosen precisely to make this balance work. Rest sits between $E_{\text{K}}$ and $E_{\text{Na}}$, much closer to $E_{\text{K}}$ because the resting potassium conductance is 35× the sodium one.

A useful way to see it: rest is the conductance-weighted average of the reversal potentials,

$$V_{\text{rest}} = \frac{g_{\text{Na}}E_{\text{Na}} + g_{\text{K}}E_{\text{K}} + g_{\text{L}}E_{\text{L}}}{g_{\text{Na}} + g_{\text{K}} + g_{\text{L}}}$$

At the spike peak $g_{\text{Na}}$ dominates and V heads for +50; during the undershoot $g_{\text{K}}$ dominates and V heads for -77.

## 5. Threshold, firing and block (why the f–I curve looks the way it does)

The full model is 4 coupled nonlinear ODEs, with no closed-form solution. Its behaviour is understood through **dynamical systems**:

- With constant $I_{\text{in}}$ there is one equilibrium. For small $I$ it is stable: the cell sits at a slightly higher V.
- At about $I \approx 6.3$ µA/cm² (measured on the port) the equilibrium loses stability through a **Hopf bifurcation** and the system settles onto a **limit cycle**: periodic spiking. HH firing starts at a nonzero rate (about 55 Hz here) rather than from 0 Hz. This is called **Type II excitability**.
- At about 63 µA/cm² the cycle disappears again: V is held so high that $h$ stays near zero, sodium channels are permanently inactivated, and the cell sits depolarised without spiking (**depolarisation block**).

[fig4_fI_curve.png](fig4_fI_curve.png) shows all three regions. The usual teaching simplification is the 2-variable **FitzHugh-Nagumo** model, which keeps the fast variable (V with $m$ folded in, since $m$ is so fast) and one slow recovery variable (standing for $h$ and $n$):

$$\dot v = v - \tfrac{v^3}{3} - w + I, \qquad \dot w = \varepsilon\,(v + a - b\,w)$$

and can be analysed on paper with nullclines.

## 6. Numerical method: forward Euler

The system is $\dot{\mathbf{y}} = \mathbf{f}(\mathbf{y}, t)$ with $\mathbf{y} = (V, m, h, n)$. Forward Euler replaces the derivative with a finite difference:

$$\mathbf{y}_{k+1} = \mathbf{y}_k + \Delta t\,\mathbf{f}(\mathbf{y}_k, t_k), \qquad t_k = k\,\Delta t$$

The local error per step is $O(\Delta t^2)$ and the global error after a fixed time is $O(\Delta t)$: halve the step, halve the error.

### Stability

Euler on the linear decay $\dot y = -\lambda y$ gives $y_{k+1} = (1 - \lambda\Delta t)\,y_k$. This decays only if $|1 - \lambda\Delta t| < 1$, that is

$$\Delta t < \frac{2}{\lambda} = 2\tau$$

Beyond that the numerical solution oscillates with growing amplitude even though the true solution decays.

Apply it to each variable. For a gate, $\lambda = 1/\tau_x$, smallest $\tau_m$ in the operating range ≈ 0.13 ms, so $\Delta t < 0.25$ ms. For the voltage, linearising gives $\lambda \approx g_{\text{total}}/C$. In your simulation the total conductance peaks at **37.2 mS/cm²** near the spike peak, so

$$\tau_V = \frac{C}{g_{\text{total}}} = \frac{1}{37.2} \approx 0.027\ \text{ms}, \qquad \Delta t < 2\tau_V \approx 0.054\ \text{ms}$$

**The voltage equation during the spike is the limiting factor.** Measured on the port ([fig3_euler_step_size.png](fig3_euler_step_size.png)): $\Delta t$ = 0.05 ms is still fine, 0.07 rings visibly at the spike peak, 0.08 goes to infinity. Your $\Delta t = 0.01$ ms is about 5× below the limit, and spike times differ from $\Delta t = 0.005$ by under 0.1 ms in the first spike.

A system whose time constants span a wide range (here 0.027 ms to 8.5 ms) is called **stiff**. Explicit methods like Euler or RK4 must use a step set by the fastest scale; implicit methods (backward Euler, `ode15s`) can take larger steps.

### Checking against MATLAB's adaptive solvers

```matlab
p = struct('C',1,'gNa',120,'gK',36,'gL',0.3,'ENa',50,'EK',-77,'EL',-54.4);
Iin = @(t) 10 * (t > 5 & t < 15);
y0 = [-65; 0.0529; 0.5961; 0.3177];
opts = odeset('MaxStep', 0.05);   % don't let it step over the stimulus edges
[t, y] = ode45(@(t,y) hh_rhs(t, y, p, Iin), [0 50], y0, opts);
plot(t, y(:,1));

function dy = hh_rhs(t, y, p, Iin)
    V = y(1); m = y(2); h = y(3); n = y(4);
    [am, bm, ah, bh, an, bn] = hh_rates(V);   % same function as in hodgkin_huxley.m
    I_ion = p.gNa*m^3*h*(V-p.ENa) + p.gK*n^4*(V-p.EK) + p.gL*(V-p.EL);
    dy = [ (Iin(t) - I_ion)/p.C;
           am*(1-m) - bm*m;
           ah*(1-h) - bh*h;
           an*(1-n) - bn*n ];
end
```

Put this in a separate file with a copy of `hh_rates` at the bottom. The spike should land at the same time as the Euler version to within about 0.05 ms.

## 7. The time vector

$$\text{linspace}(0, T, N)\ \text{has spacing}\ \frac{T}{N-1}, \qquad (0{:}N{-}1)\cdot\Delta t\ \text{has spacing}\ \Delta t$$

With $T = 50$, $N = 5000$: $50/4999 = 0.010002$ ms. To span $[0, T]$ inclusive at step $\Delta t$ you need $N = T/\Delta t + 1 = 5001$ points.

## 8. From HH to the neuron models used in networks

**Leaky integrate-and-fire** keeps only the capacitor and the leak, and replaces the spike mechanism with a rule:

$$C\frac{dV}{dt} = -g_{\text{L}}(V - E_{\text{L}}) + I_{\text{in}}, \qquad \text{if } V \ge V_{\text{th}}:\ \text{emit spike},\ V \leftarrow V_{\text{reset}}$$

Its firing rate for constant input has a closed form:

$$f(I) = \left[t_{\text{ref}} + \tau \ln\frac{I\,R}{I\,R - (V_{\text{th}} - E_{\text{L}})}\right]^{-1}, \quad \tau = C/g_{\text{L}},\ R = 1/g_{\text{L}}$$

(zero below the threshold current). This is the bridge to a **rate neuron**, where all time dynamics are dropped and only the input–output curve is kept:

$$y = f\Big(\sum_i w_i x_i + b\Big)$$

The weighted sum is the input current; $f$ is a simplified f–I curve (sigmoid, tanh, ReLU). That is the neuron of a standard artificial neural network. Training such a network means adjusting the $w_i$ by gradient descent on a loss, which has no counterpart in the HH model: HH describes how one neuron responds, not how connections learn.

## Symbol reference

| Symbol | Meaning | Value in your code |
|---|---|---|
| $V$ | membrane potential | starts at -65 mV |
| $C$ | membrane capacitance | 1 µF/cm² |
| $\bar g_{\text{Na}}, \bar g_{\text{K}}, g_{\text{L}}$ | maximal conductances | 120, 36, 0.3 mS/cm² |
| $E_{\text{Na}}, E_{\text{K}}, E_{\text{L}}$ | reversal potentials | 50, -77, -54.4 mV |
| $m, h, n$ | gate open fractions | 0.0529, 0.5961, 0.3177 at rest |
| $\alpha_x, \beta_x$ | opening, closing rates | 1/ms, functions of V |
| $x_\infty, \tau_x$ | steady state, time constant | see table in section 3 |
| $\Delta t$ | time step | 0.01 ms |
