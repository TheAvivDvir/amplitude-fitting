"""Exponent fit method (exponent_fit_method.ipynb): free stretched-exponential fit of every trace (slow)."""
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.optimize import brentq, curve_fit

from ..common import chunked_median_pulse
from ..figures import figure, points
from ..models import stretched_pulse

DESCRIPTION = ("Every trace is fitted (scipy curve_fit, all 6 parameters free) with "
               "c + theta(t-t0) A0 [exp(-((t-t0)/tau_1)^beta) - exp(-(t-t0)/tau_r)], starting from a fit to the "
               "median pulse. Amplitude = maximum of the fitted function above c. Clean = fit converged. "
               "Slow: about 1 s per trace per thread.")
PARAMS = {"t0_window": 200, "n_threads": 8}
PARAM_NAMES = ["t0", "A0", "tau_r", "tau_1", "beta", "c"]


def run(ds, run, t0_window, n_threads):
    traces, t, N, n = ds.traces, ds.t, ds.N, ds.n_samples
    median_pulse = chunked_median_pulse(traces, ds.baselines)
    k_max = int(median_pulse.argmax())
    H = median_pulse[k_max]
    onset = int(np.argmax(median_pulse > 0.02 * H))
    t_peak = k_max - onset
    tail = slice(min(k_max + 2 * t_peak, n - 100), n)
    ok_t = median_pulse[tail] > 0
    tau_1_0 = -1.0 / np.polyfit(t[tail][ok_t], np.log(median_pulse[tail][ok_t]), 1)[0]
    tau_r_0 = brentq(lambda tr: tr * tau_1_0 / (tau_1_0 - tr) * np.log(tau_1_0 / tr) - t_peak,
                     1e-3 * t_peak, min(t_peak, 0.999 * tau_1_0))
    A0_0 = H / (np.exp(-t_peak / tau_1_0) - np.exp(-t_peak / tau_r_0))
    lower = [onset - t0_window, 0, 1, 1, 0.3, -np.inf]
    upper = [onset + t0_window, np.inf, 1e5, 1e6, 3.0, np.inf]
    p_med, _ = curve_fit(stretched_pulse, t, median_pulse, p0=[onset, A0_0, tau_r_0, tau_1_0, 1.0, 0.0],
                         bounds=(lower, upper), maxfev=20000)
    run.log("Fit to the median pulse: " + ", ".join(f"{k}={v:.5g}" for k, v in zip(PARAM_NAMES, p_med)))

    def fit_one(i):
        try:
            popt, _ = curve_fit(stretched_pulse, t, traces[i], p0=list(p_med[:-1]) + [ds.baselines[i]],
                                bounds=(lower, upper), maxfev=5000)
        except (RuntimeError, ValueError):
            return None
        f = stretched_pulse(t, *popt)
        return popt, f.max() - popt[-1], float(np.sum((traces[i] - f) ** 2))

    params = np.full((N, 6), np.nan)
    amp, rss = np.full(N, np.nan), np.full(N, np.nan)
    t0 = time.time()
    with ThreadPoolExecutor(n_threads) as pool:
        for i, r in enumerate(pool.map(fit_one, range(N))):
            if r is not None:
                params[i], amp[i], rss[i] = r
            if (i + 1) % 200 == 0 or i == N - 1:
                el = time.time() - t0
                run.log(f"  {i + 1}/{N} traces fitted, {el:.0f} s elapsed, ~{el / (i + 1) * (N - i - 1):.0f} s left")
    success = np.isfinite(amp)
    chi2 = rss / ds.noise_sigma ** 2
    run.log(f"Successful fits: {success.sum()} of {N}")

    cols = {f"p:{k}": params[:, j] for j, k in enumerate(PARAM_NAMES)}
    run.set_columns(amplitude=amp, clean=success, chi2=chi2, rss=rss, **cols)
    run.set_flags({"fit failed": ~success,
                   "t0 at edge of window": success & (np.abs(params[:, 0] - onset) > 0.99 * t0_window),
                   "beta at edge of bounds": success & ((params[:, 4] < 1.01 * lower[4]) | (params[:, 4] > 0.99 * upper[4]))})
    run.set_model("function", name="stretched_pulse", param_names=np.array(PARAM_NAMES))
    run.add_stats(ndf=n - 6, corr_beta_tau1=float(np.corrcoef(params[success, 4], params[success, 3])[0, 1]))
    run.add_figure("beta_vs_tau1", figure([points(params[success, 3], params[success, 4], "traces", size=2)],
                                          title="beta vs. tau_1 (tight band = parameters trade off)",
                                          x="tau_1 (samples)", y="beta"))
