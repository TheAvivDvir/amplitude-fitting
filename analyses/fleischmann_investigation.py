"""Why does the optimal filter (Fleischmann) resolve the 122 keV line worse than the fixed-shape fit (exponent_fit_2)?

The two methods differ in three ingredients:
  1. noise weighting  - OF weights every frequency by 1/noise power (measured noise spectrum); the fit weights all
                        samples equally (= white noise)
  2. template         - OF uses the measured average pulse; exponent_fit_2 uses the analytic pulse model
  3. low frequencies  - OF ignores only DC; slow drifts inside a trace enter through the lowest frequency bins
The optimal filter is re-run with one ingredient changed at a time; every variant gets the same temperature
correction and is evaluated on the same 2813 traces with a valid temperature reading.

    python analyses/fleischmann_investigation.py
"""
import glob
import sys
import time
from pathlib import Path

import numpy as np
from numpy.fft import irfft, rfft

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from ampfit.common import fwhm_of, shift_rows, temperature_correct, temperature_valid  # noqa: E402
from ampfit.data import load_dataset  # noqa: E402
from ampfit.figures import figure, line, points  # noqa: E402
from ampfit.results import RESULTS_DIR, Run  # noqa: E402

EV = 122_000.0


def latest(method):
    d = sorted(p for p in glob.glob(str(RESULTS_DIR / f"*_{method}")) if "test" not in p)[-1]
    return Path(d), dict(np.load(Path(d) / "per_trace.npz")), dict(np.load(Path(d) / "model.npz"))


ds = load_dataset()
N, n = ds.N, ds.n_samples
traces, baselines = ds.traces, ds.baselines
n_freq = n // 2 + 1
w_bins = np.full(n_freq, 2.0)
w_bins[0] = 0.0
w_bins[-1] = 1.0
lags = np.arange(-50, 51)

of_dir, of, of_model = latest("fleischmann")
ex_dir, ex, ex_model = latest("exponent_fit_2")
p_emp = of_model["template"]                       # measured average pulse, peak 1
p_ana = ex_model["template"]                       # analytic model S(t - t0), peak 1
clean = of["clean"].astype(bool)
valid = temperature_valid(ds)


def residual_psd(p, A, shift, mask, chunk=500):
    acc = np.zeros(n_freq)
    idx_all = np.flatnonzero(mask)
    for s in range(0, len(idx_all), chunk):
        idx = idx_all[s:s + chunk]
        R = rfft(traces[idx] - baselines[idx, None], axis=1) - A[idx, None] * rfft(shift_rows(p, shift[idx]), axis=1)
        acc += (np.abs(R) ** 2).sum(axis=0)
    return acc / len(idx_all)


def optimal_filter(p, J, k_min=1, chunk=500):
    """Fleischmann's optimal filter; frequency bins k < k_min are excluded (k_min=1: only DC, as in the method)."""
    P = rfft(p)
    w = w_bins.copy()
    w[:k_min] = 0.0
    phi = np.conj(P) / J
    phi[:k_min] = 0.0
    norm = np.sum(w * np.abs(P) ** 2 / J)
    A = np.empty(N)
    for s in range(0, N, chunk):
        sl = slice(s, min(s + chunk, N))
        filt = irfft(rfft(traces[sl] - baselines[sl, None], axis=1) * phi, n, axis=1) * n / norm
        cand = filt[:, lags % n]
        rows = np.arange(cand.shape[0])
        b = np.clip(cand.argmax(axis=1), 1, len(lags) - 2)
        ym, y0, yp = cand[rows, b - 1], cand[rows, b], cand[rows, b + 1]
        curv = ym - 2 * y0 + yp
        okc = curv < 0
        cs = np.where(okc, curv, -1.0)
        A[sl] = np.where(okc, y0 - (yp - ym) ** 2 / (8 * cs), y0)
    expected_ev = 2.3548 / np.sqrt(norm) / np.median(A[clean]) * EV
    return A, expected_ev


def resolution(A):
    """FWHM in eV at 122 keV after the standard temperature correction, on the T-valid traces."""
    At, _ = temperature_correct(ds, A, clean)
    r = fwhm_of(At[valid])
    raw = fwhm_of(A[valid])
    return r["fwhm"] / r["peak"] * EV, raw["fwhm"] / raw["peak"] * EV, At


run = Run("fleischmann-investigation", {"of_run": of_dir.name, "fit_run": ex_dir.name}, ds,
          label="why OF is worse", kind="analysis")
sys.excepthook = lambda *exc: (run.fail(exc[1]), sys.__excepthook__(*exc))
run.summary["description"] = __doc__.split("\n\n")[0]
t0 = time.time()
J_meas = residual_psd(p_emp, of["A"], of["shift"], clean)
J_white = np.full(n_freq, np.median(J_meas[n_freq // 2:]))   # flat at the high-frequency noise level
J_meas_ana = residual_psd(p_ana, of["A"], of["shift"], clean)
run.log(f"noise spectra estimated in {time.time() - t0:.0f} s")

variants = [
    ("OF as in the method (measured noise, measured template)", p_emp, J_meas, 1),
    ("OF, white noise (measured template)", p_emp, J_white, 1),
    ("OF, measured noise, analytic template", p_ana, J_meas_ana, 1),
    ("OF, white noise, analytic template (≈ exponent_fit_2)", p_ana, J_white, 1),
    ("OF, measured noise, lowest 3 frequency bins dropped", p_emp, J_meas, 3),
    ("OF, measured noise, lowest 10 bins dropped", p_emp, J_meas, 10),
    ("OF, measured noise, lowest 30 bins dropped", p_emp, J_meas, 30),
    ("OF, measured noise, lowest 100 bins dropped", p_emp, J_meas, 100),
]
results = []
for name, p, J, kmin in variants:
    t0 = time.time()
    A, exp_ev = optimal_filter(p, J, kmin)
    if J is J_white:
        exp_ev = float("nan")   # a white-noise model has no meaningful resolution prediction here
    fw_t, fw_raw, At = resolution(A)
    results.append((name, fw_t, fw_raw, exp_ev, A, At))
    run.log(f"{name:<62} raw {fw_raw:6.1f} eV  T-corr {fw_t:6.1f} eV  expected {exp_ev:5.1f} eV  ({time.time() - t0:.0f} s)")
ex_t, ex_raw, ex_At = resolution(ex["amplitude"])
run.log(f"{'exponent_fit_2 (reference)':<62} raw {ex_raw:6.1f} eV  T-corr {ex_t:6.1f} eV")

# ---------------------------------------------------------------- figures
names = [r[0] for r in results] + ["exponent_fit_2 (reference)"]
run.add_figure("resolution_by_variant", figure(
    [{"type": "bar", "orientation": "h", "y": names, "x": [r[1] for r in results] + [ex_t], "name": "temperature-corrected",
      "text": [f"{v:.1f} eV" for v in [r[1] for r in results] + [ex_t]], "textposition": "outside", "cliponaxis": False},
     {"type": "scatter", "mode": "markers", "y": [r[0] for r in results], "x": [r[3] for r in results],
      "name": "expected from noise model", "marker": {"symbol": "line-ns-open", "size": 18, "line": {"width": 3}}}],
    title="Energy resolution at 122 keV (FWHM, temperature-corrected, 2813 traces with valid T4)",
    x="FWHM (eV)", y="", yaxis={"autorange": "reversed"}, margin={"l": 380, "r": 60}, height=460,
    note="Bars: measured. Markers: what the filter's own noise model predicts. One ingredient of the optimal filter is "
         "changed at a time."))

k = np.arange(1, n_freq)
P = np.abs(rfft(p_emp))
run.add_figure("noise_vs_white", figure(
    [line(k, np.sqrt(J_meas[1:]), "measured noise (clean-trace residuals)"),
     line(k, np.sqrt(J_white[1:]), "white noise at the high-frequency level", dash="dash"),
     line(k, P[1:] * np.median(of["A"][clean]), "pulse (template × amplitude)")],
    title="Noise spectrum the optimal filter uses", x="Frequency bin k", y="|DFT| (ADC counts)", logx=True, logy=True,
    note="Where the measured noise is far above white, the optimal filter gives those frequencies little weight. If that "
         "'noise' is really trace-to-trace pulse variation, the weighting is wrong."))

# what the difference between the two methods tracks
A_of = results[0][5]
d = (A_of / np.nanmedian(A_of[valid]) - ex_At / np.nanmedian(ex_At[valid])) * EV
pk = int(np.argmax(p_emp))
tail = (traces[:, pk + 1500:pk + 4500].mean(axis=1) - baselines) / ex["amplitude"]   # decay-time proxy
feat = {"baseline level (ADC)": baselines, "baseline slope (ADC/sample)": ds.baseline_slope,
        "tail / amplitude (decay-time proxy)": tail, "T4": ds.meta["T4"].astype(float), "event": np.arange(N, dtype=float)}
m = valid & np.isfinite(d)
mad = 1.4826 * np.median(np.abs(d[m] - np.median(d[m])))
m &= np.abs(d - np.median(d[m])) < 6 * mad
corr = {}
for name, f in feat.items():
    corr[name] = float(np.corrcoef(d[m], f[m])[0, 1])
    run.add_figure(f"diff_vs_{name.split()[0]}", figure(
        [points(f[m], d[m], "traces", size=3, opacity=0.5)],
        title=f"OF − exponent_fit_2 (temperature-corrected) vs. {name} · r = {corr[name]:+.2f}",
        x=name, y="Energy difference (eV)"))
run.log("correlation of (OF − fit) with: " + ", ".join(f"{k} {v:+.2f}" for k, v in corr.items()))
run.add_stats(variants={r[0]: {"fwhm_T_eV": r[1], "fwhm_raw_eV": r[2], "expected_eV": r[3]} for r in results},
              reference={"exponent_fit_2": {"fwhm_T_eV": ex_t, "fwhm_raw_eV": ex_raw}}, diff_correlations=corr,
              diff_rms_eV=float(np.std(d[m])))
run.finalize()
print(run.id)
