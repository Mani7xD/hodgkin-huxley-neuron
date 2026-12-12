# Hodgkin-Huxley Neuron Simulation

A single-compartment model of a nerve cell (squid giant axon): four differential equations for the membrane voltage **V** and the sodium and potassium gates **m, h, n**. Implemented in MATLAB and Python, with an **accuracy report** and **confidence intervals** for every run.

**Live app:** <PASTE YOUR STREAMLIT LINK HERE>
**Run it yourself (Colab):** <PASTE YOUR COLAB LINK HERE>

> Educational model. Classic squid-axon parameters (6.3 °C); not a model of any specific real neuron.

## What "accuracy" means here

The model is deterministic, so there is no test-set accuracy like a classifier. Instead every run reports:

1. **Numerical accuracy.** The forward-Euler method used in the MATLAB script is compared with an adaptive high-precision solver (DOP853, tolerance 1e-10): waveform accuracy (%), spike-time error (ms), peak-voltage error (mV).
2. **Convergence.** Euler should be first-order: halving the step halves the error.
3. **Confidence intervals.** Channel densities are scattered by 5% (one standard deviation) and the model is re-run 200 times. Two intervals are reported: the **95% CI of the mean** (precision of the average) and the range holding **95% of individual runs**.

## Results

Run on Google Colab with the default settings: step input of 10 µA/cm² from 5 to 15 ms, 50 ms duration, Euler dt = 0.01 ms. The run is deterministic, so rerunning the notebook reproduces these numbers. Raw numbers are in `results/metrics.json` and `results/report.txt`.

### 1. Numerical accuracy (forward Euler vs accurate solver)

| Measure | Value |
|---|---|
| Waveform accuracy | **99.55%** (RMS error 0.52 mV over a voltage range of about 115 mV) |
| Spikes (Euler / accurate) | 1 / 1, matched within 0.1 ms: 100% |
| Spike-time error | 0.027 ms (spike at 6.93 vs 6.90 ms) |
| Peak-voltage error | 0.28 mV (40.54 vs 40.27 mV) |

![Euler vs accurate solver](results/simulation.png)

### 2. Convergence: does a smaller step help?

| dt (ms) | RMS error (mV) | Max spike-time error (ms) | Waveform accuracy |
|---|---|---|---|
| 0.04 | 2.0217 | 0.1049 | 98.25% |
| 0.02 | 1.0377 | 0.0530 | 99.10% |
| **0.01 (MATLAB script)** | **0.5238** | **0.0267** | **99.55%** |
| 0.005 | 0.2628 | 0.0134 | 99.77% |
| 0.0025 | 0.1316 | 0.0067 | 99.89% |
| 0.00125 | 0.0659 | 0.0034 | 99.94% |

Observed order of convergence **0.99**: halving the step halves the error, as expected for a first-order method. Beyond dt of about 0.05 ms Euler rings, and at 0.08 ms it blows up.

![Convergence](results/convergence.png)

### 3. Confidence intervals under channel variability

g_Na, g_K and g_L each varied by 5% (one standard deviation), 200 runs, seed 0.

| Quantity | Mean | 95% CI of the mean | 95% of runs lie in |
|---|---|---|---|
| Runs that spiked | 200/200 (100%) | 98.1% to 100% (Wilson) | n/a |
| First-spike latency | 6.907 ms | [6.896, 6.917] ms | [6.761, 7.055] ms |
| Peak voltage | 40.18 mV | [40.08, 40.28] mV | [38.65, 41.38] mV |
| Spikes per run | 1.00 | [1.00, 1.00] | [1, 1] |

The CI of the mean shows how precisely the average is known; the last column is the spread between individual cells. Every varied cell fired exactly one spike, so this input is not close to threshold.

![Monte Carlo](results/monte_carlo.png)

### 4. Firing thresholds (f-I curve)

| Threshold | Current |
|---|---|
| Repetitive firing starts | 6.27 µA/cm² |
| Depolarisation block starts | 62.87 µA/cm² |

![f-I curve](results/fi_curve.png)

## Repository layout

```
matlab/     hodgkin_huxley.m      corrected MATLAB script
python/     hh.py                 model, solvers, accuracy, Monte Carlo, plots
            run_hh.py             command-line runner (saves everything to results/)
notebooks/  hodgkin_huxley_colab.ipynb   one-click Colab notebook
app/        app.py                Streamlit app
docs/       EXPLANATION.md, GUIDE.md, MATH.md, report (.docx), figures
results/    figures, report.txt, metrics.json
```

## Run it

```bash
pip install -r requirements.txt
python python/run_hh.py --input step --fi        # report + figures in ./results/
pip install streamlit && streamlit run app/app.py
```

Or open the Colab notebook and choose Runtime > Run all.

https://colab.research.google.com/drive/1tmREZ-mZv6VhW6l6WeXk63zJ8JMh3jXt

https://hodgkin-huxley-model.streamlit.app/

## Limitations

- Numerical accuracy is not biological accuracy: it shows the code solves the equations correctly, not that the equations match a given neuron.
- Confidence intervals depend on the chosen source of variation (here, channel densities).
- This is a biophysical model of one neuron, not an artificial neural network (see `docs/EXPLANATION.md`).

## References

- Hodgkin AL, Huxley AF. *A quantitative description of membrane current and its application to conduction and excitation in nerve.* J Physiol 117:500-544, 1952.

## License

MIT, Copyright Manishika.
