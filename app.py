"""
Hodgkin-Huxley neuron explorer (Streamlit).

Every result is checked against a high-accuracy reference solver, so each run reports how
accurate it is. A Monte Carlo tab gives 95% confidence intervals when channel densities vary.
Educational model: squid giant axon parameters (classic Hodgkin-Huxley, 6.3 C).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "python"))

import numpy as np
import pandas as pd
import streamlit as st

import hh

st.set_page_config(page_title="Hodgkin-Huxley Neuron", page_icon="⚡", layout="wide")


# ---------------- cached computations ----------------
@st.cache_data(show_spinner=False)
def run_compare(stim_kw, params, dt, t_end):
    return hh.compare(hh.Stimulus(**stim_kw), params, dt, t_end)


@st.cache_data(show_spinner=False)
def run_convergence(stim_kw, params, t_end):
    return hh.convergence(hh.Stimulus(**stim_kw), params, t_end)


@st.cache_data(show_spinner=False)
def run_mc(stim_kw, params, rel_sd, n, t_end, seed):
    return hh.monte_carlo(hh.Stimulus(**stim_kw), params, rel_sd, n, t_end, seed)


@st.cache_data(show_spinner=False)
def run_fi(params, step):
    I = np.arange(0, 160 + 1e-9, step)
    return I, hh.fi_curve(I, params), hh.find_thresholds(params)


# ---------------- sidebar ----------------
st.sidebar.title("Settings")
kind = st.sidebar.selectbox("Input current", ["step", "constant", "sine", "pulses"])
amp = st.sidebar.number_input("Amplitude (µA/cm²)", value=float(hh.DEFAULT_AMP[kind]), step=1.0)
kw = dict(kind=kind, amp=float(amp))
if kind == "step":
    kw["t_on"] = st.sidebar.number_input("Step on (ms)", value=5.0)
    kw["t_off"] = st.sidebar.number_input("Step off (ms)", value=15.0)
elif kind == "sine":
    kw["freq"] = st.sidebar.number_input("Frequency (cycles/ms)", value=0.2, step=0.02, format="%.3f")
elif kind == "pulses":
    kw["width"] = st.sidebar.number_input("Pulse width (ms)", value=1.0)
    kw["period"] = st.sidebar.number_input("Period (ms)", value=10.0)
t_end = st.sidebar.slider("Duration (ms)", 10, 200, 50, step=10)
dt = st.sidebar.select_slider("Euler time step dt (ms)", [0.001, 0.0025, 0.005, 0.01, 0.02, 0.04, 0.05],
                              value=0.01)
with st.sidebar.expander("Channel densities (mS/cm²)"):
    gNa = st.number_input("g_Na", value=120.0)
    gK = st.number_input("g_K", value=36.0)
    gL = st.number_input("g_L", value=0.3, format="%.2f")
params = dict(hh.PARAMS, gNa=float(gNa), gK=float(gK), gL=float(gL))
show_euler = st.sidebar.checkbox("Overlay forward Euler (as in the MATLAB script)", value=True)

st.title("⚡ Hodgkin-Huxley Neuron")
st.caption("Single-compartment squid-axon model. The accurate curve comes from an adaptive solver "
           "(DOP853, tolerance 1e-10); forward Euler is the method used in the MATLAB script and is "
           "checked against it. Educational tool.")

tab1, tab2, tab3, tab4, tab5 = st.tabs(
    ["Simulation", "Accuracy", "Confidence intervals", "f–I curve", "About"])

rep, eul, ref = run_compare(kw, params, dt, float(t_end))

# ---------------- tab 1 ----------------
with tab1:
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Spikes", rep["n_spikes_ref"])
    c2.metric("Peak voltage", f"{rep['peak_V_ref']:.1f} mV")
    acc = rep["waveform_accuracy_pct"]
    c3.metric("Euler waveform accuracy", "unstable" if acc != acc else f"{acc:.2f}%")
    se = rep["spike_time_err_max_ms"]
    c4.metric("Max spike-time error", "n/a" if se != se else f"{se:.3f} ms")
    st.pyplot(hh.plot_simulation(eul if show_euler else ref, ref if show_euler else None,
                                 f"Membrane potential ({kind} input)"))
    if rep["spike_times_ref"]:
        df = pd.DataFrame({"Spike #": range(1, len(rep["spike_times_ref"]) + 1),
                           "Time, accurate solver (ms)": np.round(rep["spike_times_ref"], 4)})
        if rep["spike_counts_match"]:
            df["Time, Euler (ms)"] = np.round(rep["spike_times_euler"], 4)
            df["Error (ms)"] = np.round(np.abs(np.array(rep["spike_times_euler"]) -
                                               np.array(rep["spike_times_ref"])), 4)
        st.dataframe(df, hide_index=True, width="stretch")
    else:
        st.info("No spikes for this input. Try a larger amplitude (firing starts near 6.3 µA/cm²).")

# ---------------- tab 2 ----------------
with tab2:
    st.subheader("How accurate is forward Euler at this step size?")
    st.code(hh.format_report(rep), language="text")
    st.markdown("**Waveform accuracy** = 100% − (RMS voltage error ÷ voltage range). "
                "It is the share of the trace reproduced correctly; spike timing is reported separately "
                "because it is what matters most for a neuron.")
    st.subheader("Does a smaller step help? (convergence study)")
    with st.spinner("Running convergence study..."):
        rows, order = run_convergence(kw, params, float(t_end))
    tbl = pd.DataFrame([{"dt (ms)": r["dt"], "stable": r["stable"],
                         "RMS error (mV)": r["rms_err_mV"],
                         "max spike-time error (ms)": r["spike_time_err_max_ms"],
                         "waveform accuracy (%)": r["waveform_accuracy_pct"]} for r in rows])
    a, b = st.columns([1, 1])
    a.dataframe(tbl.round(4), hide_index=True, width="stretch")
    b.pyplot(hh.plot_convergence(rows, order))
    st.caption(f"Observed order of convergence: {order:.2f}. Forward Euler is a first-order method, so "
               "halving dt should halve the error (order ≈ 1).")

# ---------------- tab 3 ----------------
with tab3:
    st.subheader("Confidence intervals when channel densities vary")
    st.markdown("The model itself is deterministic, so a confidence interval needs a source of variation. "
                "Here g_Na, g_K and g_L are each scattered randomly around their values (a stand-in for "
                "cell-to-cell variability) and the model is re-run many times with the accurate solver.")
    d1, d2, d3 = st.columns(3)
    rel = d1.slider("Variation (1 s.d., %)", 1, 20, 5) / 100
    n_runs = d2.slider("Number of runs", 50, 400, 150, step=50)
    seed = d3.number_input("Random seed", value=0, step=1)
    if st.button("Run Monte Carlo"):
        with st.spinner(f"Running {n_runs} simulations..."):
            mc = run_mc(kw, params, rel, int(n_runs), float(t_end), int(seed))
        st.code(hh.format_mc(mc), language="text")
        st.pyplot(hh.plot_monte_carlo(mc))
        st.caption("95% CI of the mean = how precisely the average is known (shrinks with more runs). "
                   "'95% of runs lie in' = the spread between individual cells (does not shrink).")

# ---------------- tab 4 ----------------
with tab4:
    st.subheader("Firing rate versus constant input current")
    step = st.select_slider("Current step (µA/cm²)", [8.0, 4.0, 2.0], value=4.0)
    if st.button("Compute f–I curve (about 10-30 s)"):
        with st.spinner("Computing..."):
            I, fi, th = run_fi(params, step)
        st.pyplot(hh.plot_fi(I, fi, th))
        st.write(f"Repetitive firing starts near **{th['onset_uA_cm2']:.2f} µA/cm²** and stops "
                 f"(depolarisation block) near **{th['block_uA_cm2']:.2f} µA/cm²**. "
                 "The rising part is what a ReLU or sigmoid in an artificial neural network abstracts.")

# ---------------- tab 5 ----------------
with tab5:
    st.markdown("""
**What this is.** A single patch of nerve membrane: a capacitor with sodium, potassium and leak channels,
described by four differential equations (V, m, h, n).

**What 'accuracy' means here.** The model is deterministic, so accuracy is *numerical*: how closely the
solver reproduces the exact solution of the equations. Every run is compared against an adaptive
high-precision solver and reported as waveform accuracy (%), spike-time error (ms) and peak error (mV).
The confidence intervals come from varying channel densities, not from measurement noise.

**What it does not tell you.** How well the model matches a real neuron. These are the classic squid-axon
parameters at 6.3 °C; real mammalian neurons differ.

**Not a neural network.** It is a biophysical model of one neuron. See the repository docs for how it
relates to artificial and spiking neural networks.
""")
