"""
Command-line runner: simulate, check accuracy, build confidence intervals, save everything.

  python python/run_hh.py                      # step input, all checks
  python python/run_hh.py --input constant --amp 10 --mc-n 300 --fi

Outputs go to ./results/ (figures, report.txt, metrics.json).
"""
import argparse
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hh


def jsonable(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default="step", choices=["step", "constant", "sine", "pulses"])
    ap.add_argument("--amp", type=float, default=None, help="current amplitude (uA/cm^2)")
    ap.add_argument("--dt", type=float, default=0.01, help="Euler time step (ms)")
    ap.add_argument("--t-end", type=float, default=50.0)
    ap.add_argument("--mc-n", type=int, default=200, help="Monte Carlo runs (0 = skip)")
    ap.add_argument("--rel-sd", type=float, default=0.05, help="relative s.d. of channel densities")
    ap.add_argument("--fi", action="store_true", help="also compute the f-I curve and thresholds")
    ap.add_argument("--out", default="results")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    stim = hh.make_stimulus(a.input, a.amp)
    text, metrics = [], {"input": a.input, "amp": stim.amp, "t_end": a.t_end}

    rep, eul, ref = hh.compare(stim, dt=a.dt, t_end=a.t_end)
    text += [f"Input: {a.input}, amplitude {stim.amp:g} uA/cm^2, {a.t_end:g} ms", "", hh.format_report(rep)]
    metrics["accuracy"] = rep
    hh.plot_simulation(eul, ref, f"Hodgkin-Huxley: {a.input} input").savefig(
        os.path.join(a.out, "simulation.png"), dpi=150)

    rows, order = hh.convergence(stim, t_end=a.t_end)
    text += ["", f"Convergence study (observed order {order:.2f}; forward Euler should give ~1.0)",
             f"  {'dt (ms)':>9}{'RMS err (mV)':>14}{'max spike err (ms)':>20}{'waveform acc %':>16}"]
    for r in rows:
        text.append(f"  {r['dt']:>9g}{r['rms_err_mV']:>14.4f}{r['spike_time_err_max_ms']:>20.4f}{r['waveform_accuracy_pct']:>16.2f}")
    metrics["convergence"] = {"order": order, "rows": rows}
    hh.plot_convergence(rows, order).savefig(os.path.join(a.out, "convergence.png"), dpi=150)

    if a.mc_n > 0:
        mc = hh.monte_carlo(stim, rel_sd=a.rel_sd, n=a.mc_n, t_end=a.t_end)
        text += ["", hh.format_mc(mc)]
        metrics["monte_carlo"] = {k: v for k, v in mc.items() if k not in ("counts", "latency", "peak")}
        hh.plot_monte_carlo(mc).savefig(os.path.join(a.out, "monte_carlo.png"), dpi=150)

    if a.fi:
        I = np.arange(0, 160, 2.0)
        fi = hh.fi_curve(I)
        th = hh.find_thresholds()
        text += ["", f"Firing onset  : {th['onset_uA_cm2']:.2f} uA/cm^2",
                 f"Depol. block  : {th['block_uA_cm2']:.2f} uA/cm^2"]
        metrics["thresholds"] = th
        hh.plot_fi(I, fi, th).savefig(os.path.join(a.out, "fi_curve.png"), dpi=150)

    report = "\n".join(text)
    print(report)
    open(os.path.join(a.out, "report.txt"), "w").write(report + "\n")
    json.dump(metrics, open(os.path.join(a.out, "metrics.json"), "w"), indent=2, default=jsonable)
    print(f"\nSaved to ./{a.out}/")


if __name__ == "__main__":
    main()
