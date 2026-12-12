"""
hh.py - Hodgkin-Huxley single-neuron model (squid giant axon, -65 mV convention).

Everything the project needs in one file:
  * the model and two solvers
      - simulate_euler      : forward Euler, identical to the corrected MATLAB script
      - simulate_reference  : adaptive high-accuracy solver (DOP853, rtol 1e-10)
  * accuracy checks: Euler vs the reference (spike-time error, waveform error, % accuracy)
  * a step-size convergence study (does halving dt halve the error?)
  * Monte Carlo over channel densities -> 95% confidence/prediction intervals
  * f-I curve and the two firing thresholds
  * plotting helpers

Units: mV, ms, uA/cm^2, mS/cm^2, uF/cm^2.
"""
import math
from dataclasses import dataclass

import numpy as np
from scipy import stats
from scipy.integrate import solve_ivp

PARAMS = dict(C=1.0, gNa=120.0, gK=36.0, gL=0.3, ENa=50.0, EK=-77.0, EL=-54.4)
V_REST = -65.0
DEFAULT_AMP = {"sine": 10.0, "constant": 10.0, "step": 10.0, "pulses": 20.0}


# --------------------------------------------------------------------------
# Model
# --------------------------------------------------------------------------
def rates(V):
    """Opening/closing rates (1/ms). Exact limits are used at the 0/0 points."""
    x = V + 40.0
    am = 1.0 if abs(x) < 1e-12 else 0.1 * x / (-math.expm1(-x / 10.0))
    bm = 4.0 * math.exp(-(V + 65.0) / 18.0)
    ah = 0.07 * math.exp(-(V + 65.0) / 20.0)
    bh = 1.0 / (1.0 + math.exp(-(V + 35.0) / 10.0))
    y = V + 55.0
    an = 0.1 if abs(y) < 1e-12 else 0.01 * y / (-math.expm1(-y / 10.0))
    bn = 0.125 * math.exp(-(V + 65.0) / 80.0)
    return am, bm, ah, bh, an, bn


def steady_state(V=V_REST):
    """Resting values of the gates m, h, n at voltage V."""
    am, bm, ah, bh, an, bn = rates(V)
    return am / (am + bm), ah / (ah + bh), an / (an + bn)


@dataclass
class Stimulus:
    """Injected current (uA/cm^2). Positive = depolarising."""
    kind: str = "step"       # 'sine' | 'constant' | 'step' | 'pulses'
    amp: float = 10.0
    freq: float = 0.2        # sine: cycles per ms (0.2 = 200 Hz)
    t_on: float = 5.0        # step: on/off times (ms)
    t_off: float = 15.0
    width: float = 1.0       # pulses: width and period (ms)
    period: float = 10.0

    def current(self, t):
        t = np.asarray(t, dtype=float)
        if self.kind == "sine":
            return self.amp * np.sin(2 * np.pi * self.freq * t)
        if self.kind == "constant":
            return self.amp * np.ones_like(t)
        if self.kind == "step":
            return self.amp * ((t > self.t_on) & (t < self.t_off))
        if self.kind == "pulses":
            return self.amp * (np.mod(t, self.period) < self.width)
        raise ValueError(f"unknown stimulus kind: {self.kind}")

    @property
    def piecewise_constant(self):
        return self.kind in ("constant", "step", "pulses")

    def breakpoints(self, t_end):
        """Times where the current jumps (the adaptive solver restarts there)."""
        if self.kind == "step":
            return [self.t_on, self.t_off]
        if self.kind == "pulses":
            pts = []
            for k in range(int(t_end // self.period) + 2):
                pts += [k * self.period, k * self.period + self.width]
            return pts
        return []


def make_stimulus(kind="step", amp=None, **kw):
    return Stimulus(kind=kind, amp=DEFAULT_AMP[kind] if amp is None else amp, **kw)


def _rhs(t, y, p, I):
    V, m, h, n = y
    am, bm, ah, bh, an, bn = rates(V)
    I_ion = (p["gNa"] * m**3 * h * (V - p["ENa"]) + p["gK"] * n**4 * (V - p["EK"])
             + p["gL"] * (V - p["EL"]))
    return [(I(t) - I_ion) / p["C"], am * (1 - m) - bm * m,
            ah * (1 - h) - bh * h, an * (1 - n) - bn * n]


def _spike_event(t, y, *args):
    return y[0]            # upward crossing of 0 mV
_spike_event.direction = 1


# --------------------------------------------------------------------------
# Solvers
# --------------------------------------------------------------------------
@dataclass
class SimResult:
    t: np.ndarray
    V: np.ndarray
    m: np.ndarray
    h: np.ndarray
    n: np.ndarray
    I: np.ndarray
    spikes: np.ndarray
    method: str


def spike_times(t, V, thr=0.0):
    """Upward threshold crossings, linearly interpolated between samples."""
    ok = np.isfinite(V)
    t, V = t[ok], V[ok]
    idx = np.where((V[:-1] < thr) & (V[1:] >= thr))[0]
    if len(idx) == 0:
        return np.array([])
    return t[idx] + (thr - V[idx]) * (t[idx + 1] - t[idx]) / (V[idx + 1] - V[idx])


def simulate_euler(stim, p=PARAMS, dt=0.01, t_end=50.0, V0=V_REST):
    """Forward Euler. Same scheme as the corrected MATLAB script (update from one time point)."""
    n_steps = int(round(t_end / dt)) + 1
    t = np.arange(n_steps) * dt
    I = np.atleast_1d(stim.current(t))
    Y = np.full((4, n_steps), np.nan)
    V = V0
    m, h, n = steady_state(V0)
    Y[:, 0] = (V, m, h, n)
    try:
        for i in range(n_steps - 1):
            am, bm, ah, bh, an, bn = rates(V)
            I_ion = (p["gNa"] * m**3 * h * (V - p["ENa"]) + p["gK"] * n**4 * (V - p["EK"])
                     + p["gL"] * (V - p["EL"]))
            dV = (I[i] - I_ion) / p["C"]
            V = V + dt * dV
            m = m + dt * (am * (1 - m) - bm * m)
            h = h + dt * (ah * (1 - h) - bh * h)
            n = n + dt * (an * (1 - n) - bn * n)
            Y[:, i + 1] = (V, m, h, n)
    except (OverflowError, FloatingPointError):
        pass                      # numerical blow-up: the rest stays NaN
    return SimResult(t, Y[0], Y[1], Y[2], Y[3], I, spike_times(t, Y[0]), f"Euler dt={dt:g}")


def simulate_reference(stim, p=PARAMS, t_end=50.0, t_out=None, V0=V_REST,
                       rtol=1e-10, atol=1e-12):
    """High-accuracy adaptive solution (DOP853). Spike times come from exact event detection.
    The solver restarts at every jump of the stimulus so discontinuities cost no accuracy."""
    t_out = np.arange(0, t_end + 1e-9, 0.01) if t_out is None else np.asarray(t_out, float)
    t_end = float(t_out[-1])
    breaks = sorted({0.0, t_end} | {b for b in stim.breakpoints(t_end) if 0 < b < t_end})
    y = np.array([V0, *steady_state(V0)])
    Y = np.full((4, len(t_out)), np.nan)
    spikes, col = [], 0
    for s, (a, b) in enumerate(zip(breaks[:-1], breaks[1:])):
        last = s == len(breaks) - 2
        if stim.piecewise_constant:
            c = float(stim.current(0.5 * (a + b)))
            I = lambda t, c=c: c
        else:
            I = lambda t: float(stim.current(t))
        mask = (t_out >= a) & ((t_out <= b) if last else (t_out < b))
        pts = t_out[mask]
        ev = pts if (len(pts) and pts[-1] == b) else np.append(pts, b)
        sol = solve_ivp(_rhs, (a, b), y, args=(p, I), method="DOP853", t_eval=ev,
                        rtol=rtol, atol=atol, events=_spike_event)
        k = len(pts)
        Y[:, col:col + k] = sol.y[:, :k]
        col += k
        y = sol.y[:, -1]
        spikes += list(sol.t_events[0])
    return SimResult(t_out, Y[0], Y[1], Y[2], Y[3], np.atleast_1d(stim.current(t_out)),
                     np.array(sorted(spikes)), "Reference (DOP853, rtol=1e-10)")


# --------------------------------------------------------------------------
# Accuracy: Euler vs the reference solution
# --------------------------------------------------------------------------
def compare(stim, p=PARAMS, dt=0.01, t_end=50.0, tol_ms=0.1):
    """Return (report dict, euler result, reference result on the same time grid)."""
    eul = simulate_euler(stim, p, dt, t_end)
    ref = simulate_reference(stim, p, t_out=eul.t)
    err = eul.V - ref.V
    stable = bool(np.all(np.isfinite(err)))
    rms = float(np.sqrt(np.mean(err**2))) if stable else float("nan")
    span = float(np.ptp(ref.V))
    nrmse = 100 * rms / span if stable else float("nan")

    se, sr = eul.spikes, ref.spikes
    used, matched = set(), 0
    for r in sr:                                    # match each reference spike to the nearest Euler spike
        if len(se):
            j = int(np.argmin(np.abs(se - r)))
            if j not in used and abs(se[j] - r) <= tol_ms:
                used.add(j); matched += 1
    if len(sr) == 0:
        pct_matched = 100.0 if len(se) == 0 else 0.0
    else:
        pct_matched = 100.0 * matched / len(sr)
    terr = np.abs(se - sr) if (len(se) == len(sr) and len(sr)) else np.array([])

    rep = dict(
        dt=dt, stable=stable, n_spikes_euler=int(len(se)), n_spikes_ref=int(len(sr)),
        spike_counts_match=bool(len(se) == len(sr)),
        spike_times_euler=[float(x) for x in se], spike_times_ref=[float(x) for x in sr],
        spike_time_err_mean_ms=float(terr.mean()) if len(terr) else float("nan"),
        spike_time_err_max_ms=float(terr.max()) if len(terr) else float("nan"),
        spikes_matched_pct=pct_matched, tol_ms=tol_ms,
        peak_V_euler=float(np.nanmax(eul.V)), peak_V_ref=float(np.max(ref.V)),
        peak_err_mV=float(abs(np.nanmax(eul.V) - np.max(ref.V))) if stable else float("nan"),
        rms_err_mV=rms, max_err_mV=float(np.max(np.abs(err))) if stable else float("nan"),
        nrmse_pct=nrmse, waveform_accuracy_pct=100 - nrmse if stable else float("nan"),
    )
    return rep, eul, ref


def format_report(rep):
    f = lambda x, fmt: "n/a" if x != x else format(x, fmt)
    lines = [
        f"Forward Euler (dt = {rep['dt']:g} ms) vs adaptive reference (rtol = 1e-10)",
        f"  Numerically stable            : {'yes' if rep['stable'] else 'NO (blew up)'}",
        f"  Spikes (Euler / reference)    : {rep['n_spikes_euler']} / {rep['n_spikes_ref']}",
        f"  Spike-time error mean / max   : {f(rep['spike_time_err_mean_ms'], '.4f')} / "
        f"{f(rep['spike_time_err_max_ms'], '.4f')} ms",
        f"  Spikes matched within {rep['tol_ms']:g} ms : {rep['spikes_matched_pct']:.1f}%",
        f"  Peak voltage error            : {f(rep['peak_err_mV'], '.3f')} mV "
        f"({rep['peak_V_euler']:.2f} vs {rep['peak_V_ref']:.2f})",
        f"  Waveform RMS error            : {f(rep['rms_err_mV'], '.3f')} mV "
        f"(max {f(rep['max_err_mV'], '.3f')} mV)",
        f"  Waveform accuracy             : {f(rep['waveform_accuracy_pct'], '.2f')}%   "
        f"(= 100% - RMS error / voltage range)",
    ]
    return "\n".join(lines)


def convergence(stim, p=PARAMS, t_end=50.0, dts=(0.04, 0.02, 0.01, 0.005, 0.0025, 0.00125)):
    """Error vs step size. Returns (rows, observed order of convergence)."""
    rows = []
    for dt in dts:
        rep, _, _ = compare(stim, p, dt, t_end)
        rows.append(rep)
    good = [(r["dt"], r["rms_err_mV"]) for r in rows
            if r["stable"] and r["dt"] <= 0.02 and r["rms_err_mV"] > 0]
    order = float("nan")
    if len(good) >= 3:
        order = float(np.polyfit(np.log([g[0] for g in good]), np.log([g[1] for g in good]), 1)[0])
    return rows, order


# --------------------------------------------------------------------------
# Confidence intervals: Monte Carlo over channel densities
# --------------------------------------------------------------------------
def _mean_ci(x, level=0.95):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 2:
        return dict(n=int(len(x)), mean=float("nan"), sd=float("nan"), ci_lo=float("nan"),
                    ci_hi=float("nan"), p_lo=float("nan"), p_hi=float("nan"))
    mean, sd = x.mean(), x.std(ddof=1)
    half = stats.t.ppf(0.5 + level / 2, len(x) - 1) * sd / math.sqrt(len(x))
    lo, hi = np.percentile(x, [(1 - level) / 2 * 100, (1 + level) / 2 * 100])
    return dict(n=int(len(x)), mean=float(mean), sd=float(sd), ci_lo=float(mean - half),
                ci_hi=float(mean + half), p_lo=float(lo), p_hi=float(hi))


def monte_carlo(stim, base=PARAMS, rel_sd=0.05, n=200, t_end=50.0, seed=0,
                vary=("gNa", "gK", "gL")):
    """Re-run the model n times with channel densities scattered by rel_sd (e.g. 0.05 = 5%).
    Reports mean, 95% CI of the mean, and the 2.5-97.5% range of individual runs."""
    rng = np.random.default_rng(seed)
    grid = np.arange(0, t_end + 1e-9, 0.02)
    counts, latency, peak = [], [], []
    for _ in range(n):
        p = dict(base)
        for k in vary:
            p[k] = base[k] * max(0.2, rng.normal(1.0, rel_sd))
        r = simulate_reference(stim, p, t_out=grid, rtol=1e-8, atol=1e-10)
        counts.append(len(r.spikes))
        latency.append(r.spikes[0] if len(r.spikes) else np.nan)
        peak.append(np.max(r.V))
    counts = np.array(counts)
    k = int((counts > 0).sum())
    ci = stats.binomtest(k, n).proportion_ci(confidence_level=0.95, method="wilson")
    return dict(n=n, rel_sd=rel_sd, seed=seed, counts=counts, latency=np.array(latency),
                peak=np.array(peak),
                spike_count=_mean_ci(counts), first_spike_latency_ms=_mean_ci(latency),
                peak_V_mV=_mean_ci(peak),
                fraction_spiking=dict(k=k, n=n, p=k / n, ci_lo=float(ci.low), ci_hi=float(ci.high)))


# --------------------------------------------------------------------------
# f-I curve and thresholds
# --------------------------------------------------------------------------
def firing_rate(I_amp, p=PARAMS, t_end=400.0, t_skip=100.0):
    """Steady firing rate (Hz) for a constant current; the first t_skip ms are ignored."""
    r = simulate_reference(Stimulus("constant", amp=I_amp), p, t_out=np.array([0.0, t_end]),
                           rtol=1e-8, atol=1e-10)
    sp = r.spikes[r.spikes > t_skip]
    return 1000.0 / float(np.mean(np.diff(sp))) if len(sp) >= 2 else 0.0


def fi_curve(currents, p=PARAMS):
    return np.array([firing_rate(i, p) for i in currents])


def find_thresholds(p=PARAMS, tol=0.02):
    """Onset of repetitive firing, and onset of depolarisation block (bisection)."""
    lo, hi = 0.0, 20.0
    onset = float("nan")
    if firing_rate(lo, p) == 0 and firing_rate(hi, p) > 0:
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            lo, hi = (lo, mid) if firing_rate(mid, p) > 0 else (mid, hi)
        onset = hi
    lo, hi = 40.0, 120.0
    block = float("nan")
    if firing_rate(lo, p) > 0 and firing_rate(hi, p) == 0:
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if firing_rate(mid, p) > 0 else (lo, mid)
        block = lo
    return dict(onset_uA_cm2=onset, block_uA_cm2=block)


# --------------------------------------------------------------------------
# Plots
# --------------------------------------------------------------------------
def plot_simulation(res, ref=None, title=""):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 1, figsize=(10, 7.5), sharex=True)
    if ref is not None:
        ax[0].plot(ref.t, ref.V, color="tab:green", lw=2.2, alpha=0.6, label="reference (accurate)")
    ax[0].plot(res.t, res.V, "k", lw=1, label=res.method)
    ax[0].set_ylabel("V (mV)"); ax[0].set_title(title or "Membrane potential"); ax[0].legend(loc="upper right")
    ax[1].plot(res.t, res.m, label="m"); ax[1].plot(res.t, res.h, label="h"); ax[1].plot(res.t, res.n, label="n")
    ax[1].set_ylabel("gate value"); ax[1].set_title("Gating variables"); ax[1].legend(loc="upper right")
    ax[2].plot(res.t, res.I, "r"); ax[2].set_ylabel("I (uA/cm$^2$)"); ax[2].set_xlabel("Time (ms)")
    ax[2].set_title("Injected current")
    for a in ax:
        a.grid(alpha=0.3)
    fig.tight_layout()
    return fig


def plot_convergence(rows, order):
    import matplotlib.pyplot as plt
    ok = [r for r in rows if r["stable"] and r["rms_err_mV"] > 0]
    dts = np.array([r["dt"] for r in ok]); rms = np.array([r["rms_err_mV"] for r in ok])
    fig, ax = plt.subplots(figsize=(6, 4.2))
    ax.loglog(dts, rms, "o-", label="Euler RMS error")
    ax.loglog(dts, rms[0] * dts / dts[0], "k--", alpha=0.5, label="slope 1 (first order)")
    ax.set_xlabel("time step dt (ms)"); ax.set_ylabel("RMS voltage error (mV)")
    ax.set_title(f"Convergence (observed order {order:.2f})" if order == order else "Convergence")
    ax.grid(alpha=0.3, which="both"); ax.legend()
    fig.tight_layout()
    return fig


def plot_monte_carlo(mc):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
    specs = [("counts", "spike_count", "Spikes per run"),
             ("latency", "first_spike_latency_ms", "First-spike latency (ms)"),
             ("peak", "peak_V_mV", "Peak voltage (mV)")]
    for a, (key, name, label) in zip(ax, specs):
        x = mc[key]; x = x[np.isfinite(x)]
        s = mc[name]
        a.hist(x, bins=min(20, max(5, int(len(np.unique(x))))), color="#8aa", edgecolor="w")
        a.axvspan(s["p_lo"], s["p_hi"], color="orange", alpha=0.2, label="95% of runs")
        a.axvline(s["mean"], color="k"); a.set_xlabel(label); a.set_ylabel("runs")
        a.legend(loc="upper right", fontsize=8)
    fig.suptitle(f"Monte Carlo: channel densities varied by {mc['rel_sd']*100:g}% (n={mc['n']})")
    fig.tight_layout()
    return fig


def plot_fi(currents, rates_hz, thresholds=None):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 3.8))
    ax.plot(currents, rates_hz, "o-", ms=3, color="#2c3e50")
    if thresholds:
        for k, lab in (("onset_uA_cm2", "firing onset"), ("block_uA_cm2", "depolarisation block")):
            v = thresholds.get(k, float("nan"))
            if v == v:
                ax.axvline(v, color="r", ls="--", alpha=0.6)
                ax.text(v, ax.get_ylim()[1] * 0.92, f" {lab}\n {v:.2f}", color="r", fontsize=8)
    ax.set_xlabel("constant input current (uA/cm$^2$)"); ax.set_ylabel("steady firing rate (Hz)")
    ax.set_title("f-I curve: the neuron's 'activation function'"); ax.grid(alpha=0.3)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------------
# Text summary of a Monte Carlo run
# --------------------------------------------------------------------------
def format_mc(mc):
    fs = mc["fraction_spiking"]
    out = [f"Monte Carlo: {mc['n']} runs, gNa/gK/gL each scattered by {mc['rel_sd']*100:g}% (1 s.d.), seed {mc['seed']}",
           f"  Runs that spiked          : {fs['k']}/{fs['n']} = {100*fs['p']:.1f}%   (95% CI {100*fs['ci_lo']:.1f}-{100*fs['ci_hi']:.1f}%, Wilson)",
           f"  {'Quantity':<26}{'mean':>9}{'95% CI of mean':>24}{'95% of runs lie in':>26}"]
    for key, name, unit in (("spike_count", "Spikes per run", ""),
                            ("first_spike_latency_ms", "First-spike latency", " ms"),
                            ("peak_V_mV", "Peak voltage", " mV")):
        s = mc[key]
        if s["n"] < 2:
            out.append(f"  {name:<26}{'n/a':>9}")
            continue
        out.append(f"  {name+unit:<26}{s['mean']:>9.3f}   [{s['ci_lo']:>8.3f}, {s['ci_hi']:>8.3f}]   [{s['p_lo']:>8.3f}, {s['p_hi']:>8.3f}]")
    return "\n".join(out)
