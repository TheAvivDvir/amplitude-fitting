"""Z-score + MINUIT (zscore_minuit_method.ipynb): clean selection with a fixed shape, then a free 8-parameter
MINUIT fit of every trace with the full model (slow)."""
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from iminuit import Minuit
from iminuit.cost import LeastSquares
from scipy.optimize import minimize_scalar

from ..figures import figure, points
from ..models import SHAPE_BOUNDS, SHAPES, full_model, shape_full
from . import _shape

DESCRIPTION = ("Clean traces selected as in exponent_fit_2 (fixed shape, robust z-score, iterated). Then every trace "
               "is fitted with MINUIT, all 8 parameters of the full model free, starting from the final shape. "
               "Amplitude = peak of the fitted function above c.")
PARAMS = {"max_shift": 50, "z_cut": 5.0, "n_iter_max": 4, "stable_fraction": 0.002, "t0_window": 200,
          "n_threads": 16}
FULL_NAMES = ["t0", "A0", "c"] + SHAPES["full"][1]


def run(ds, run, max_shift, z_cut, n_iter_max, stable_fraction, t0_window, n_threads):
    t, N, n, traces, noise = ds.t, ds.N, ds.n_samples, ds.traces, ds.noise_sigma
    _, p_shape = _shape.median_pulse_start(ds, "full", t0_window, run.log)
    p_shape, S, fp, chi2_fixed, clean, flags = _shape.iterate_clean(
        ds, p_shape, "full", max_shift, z_cut, n_iter_max, stable_fraction, t0_window, run.log)

    def shape_peak(sp):
        dt = np.arange(1.0, n)
        k = dt[np.argmax(shape_full(dt, *sp))]
        res = minimize_scalar(lambda x: -shape_full(x, *sp), bounds=(max(k - 1, 1e-6), k + 1), method="bounded")
        return -res.fun

    sp0 = np.clip(p_shape[3:], np.array(SHAPE_BOUNDS["full"][0]) + 1e-6, np.array(SHAPE_BOUNDS["full"][1]) - 1e-6)
    peak0 = shape_peak(sp0)

    def fit_one(i):
        t0_start = p_shape[0] + fp["shift"][i]
        start = dict(zip(FULL_NAMES, [t0_start, max(fp["A"][i], 1.0) / peak0, fp["c"][i], *sp0]))
        m = Minuit(LeastSquares(t, traces[i], noise[i], full_model), **start)
        m.limits["t0"] = (t0_start - t0_window, t0_start + t0_window)
        m.limits["A0"] = (0, None)
        for k, lo, hi in zip(SHAPES["full"][1], *SHAPE_BOUNDS["full"]):
            m.limits[k] = (lo, hi)
        m.migrad()
        if not m.valid:
            m.migrad()
        p = np.array(m.values)
        return p, p[1] * shape_peak(p[3:]), m.fval, m.valid

    params = np.zeros((N, len(FULL_NAMES)))
    amp, chi2, valid = np.zeros(N), np.zeros(N), np.zeros(N, bool)
    t0 = time.time()
    with ThreadPoolExecutor(n_threads) as pool:
        for i, (p, a, c2, v) in enumerate(pool.map(fit_one, range(N))):
            params[i], amp[i], chi2[i], valid[i] = p, a, c2, v
            if (i + 1) % 200 == 0 or i + 1 == N:
                el = time.time() - t0
                run.log(f"  {i + 1:6d} / {N} traces fitted, {el:.0f} s elapsed, ~{el / (i + 1) * (N - i - 1):.0f} s left")
    ndf = n - len(FULL_NAMES)
    run.log(f"MINUIT: {valid.sum()} of {N} fits valid; median reduced chi2 clean {np.median(chi2[clean]) / ndf:.3g}")

    run.set_columns(amplitude=amp, clean=clean, chi2=chi2, minuit_valid=valid, chi2_fixed_shape=chi2_fixed,
                    shift=fp["shift"], **{f"p:{k}": params[:, j] for j, k in enumerate(FULL_NAMES)})
    run.set_flags({**flags, "MINUIT fit invalid": ~valid})
    run.set_model("function", name="full_model", param_names=np.array(FULL_NAMES))
    run.add_stats(ndf=ndf, n_minuit_valid=int(valid.sum()))
    run.add_figure("tau2_vs_beta", figure([points(params[clean, 6], params[clean, 7], "clean traces", size=2)],
                                          title="beta vs. tau_2 (clean traces)", x="tau_2 (samples)", y="beta"))
