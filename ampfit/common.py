"""Helpers shared by all methods (ported from the notebooks)."""
from __future__ import annotations

import numpy as np


def robust_sigma(x: np.ndarray) -> float:
    x = np.asarray(x)
    x = x[np.isfinite(x)]
    return float(1.4826 * np.median(np.abs(x - np.median(x))))


def robust_z(x: np.ndarray) -> np.ndarray:
    med = np.nanmedian(x)
    mad = 1.4826 * np.nanmedian(np.abs(x - med))
    return (x - med) / (mad if mad > 0 else 1.0)


def histogram_fwhm(counts, edges):
    """FWHM read directly off a histogram (no fit): walk out from the highest bin to the first bins
    below half of its height on each side, and interpolate linearly between bin centers.
    Returns (fwhm, peak_position, half_height, x_left, x_right)."""
    centers = 0.5 * (edges[:-1] + edges[1:])
    i_max = int(np.argmax(counts))
    half = counts[i_max] / 2
    l = i_max
    while l > 0 and counts[l] > half:
        l -= 1
    r = i_max
    while r < len(counts) - 1 and counts[r] > half:
        r += 1
    x_left = np.interp(half, [counts[l], counts[min(l + 1, len(counts) - 1)]],
                       [centers[l], centers[min(l + 1, len(counts) - 1)]])
    x_right = np.interp(half, [counts[r], counts[max(r - 1, 0)]], [centers[r], centers[max(r - 1, 0)]])
    return float(x_right - x_left), float(centers[i_max]), float(half), float(x_left), float(x_right)


def auto_bins(values: np.ndarray, reference: np.ndarray | None = None, bin_width: float = 2.0,
              n_sigma: float = 10.0, max_bins: int = 2000) -> np.ndarray:
    """Bins of width bin_width (ADC counts) over median +- n_sigma robust sigma of `reference` (default: values)."""
    ref = values if reference is None else reference
    ref = ref[np.isfinite(ref)]
    med, rs = np.median(ref), robust_sigma(ref)
    if rs <= 0:
        rs = max(abs(med) * 1e-3, 1.0)
    lo, hi = med - n_sigma * rs, med + n_sigma * rs
    if (hi - lo) / bin_width > max_bins:
        bin_width = (hi - lo) / max_bins
    return np.arange(lo, hi + bin_width, bin_width)


FWHM_PER_SIGMA = 2 * np.sqrt(2 * np.log(2))  # 2.3548
LINE_ENERGY_KEV = 122.0  # energy of the main line; calibration: E = amplitude * 122 keV / fitted line position


def gaussian(x, A, mu, sigma):
    return A * np.exp(-0.5 * ((x - mu) / sigma) ** 2)


def gaussian_binned(lo_hi, A, mu, sigma):
    """Expected counts per bin of a Gaussian with peak height A (counts per bin width): A/bw * integral over the bin.
    lo_hi = (bin lower edges, bin upper edges). Unlike gaussian() at the bin centres, this does not widen the fitted
    sigma when the bins are not small compared with the line (centre-sampling biases sigma^2 by about +bw^2/12)."""
    from scipy.special import erf
    lo, hi = lo_hi
    s = abs(sigma) * np.sqrt(2)
    return A * abs(sigma) * np.sqrt(np.pi / 2) * (erf((hi - mu) / s) - erf((lo - mu) / s)) / (hi - lo)


AUTO_BIN_ADC = np.arange(1, 33) * 0.25   # candidate bin widths (ADC counts) for optimal_bin_width; dashboard: same


def optimal_bin_width(values: np.ndarray, n_sigma: float = 6.0) -> float:
    """Shimazaki-Shinomoto optimal histogram bin width (ADC counts) for the line region median +- n_sigma robust sigma:
    minimises (2 mean - variance) / width^2 of the bin counts over AUTO_BIN_ADC. Dashboard: optimalBinAdc (identical)."""
    v = values[np.isfinite(values)]
    med, rs = np.median(v), robust_sigma(v)
    lo, hi = med - n_sigma * rs, med + n_sigma * rs
    v = v[(v >= lo) & (v < hi)]
    best, best_cost = float(AUTO_BIN_ADC[0]), np.inf
    for bw in AUTO_BIN_ADC:
        nb = int(np.ceil((hi - lo) / bw))
        if nb < 4:
            continue
        k = np.bincount(np.minimum(((v - lo) / bw).astype(int), nb - 1), minlength=nb).astype(float)
        cost = (2 * k.mean() - k.var()) / bw ** 2
        if cost < best_cost:
            best, best_cost = float(bw), cost
    return best


def gaussian_fit_fwhm(counts, edges, window: float = 2.5, n_iter: int = 3) -> dict:
    """FWHM from a Gaussian fitted to the histogram peak.

    The Gaussian is integrated over each bin (gaussian_binned), so the result does not depend on the bin width.
    Fit to the bin counts (Poisson weights sqrt(max(count, 1))) of the bins whose centres lie within
    mu +- window * sigma; the window is re-centred on the fit and the fit repeated n_iter times.
    Starting values: highest bin and the FWHM read off the histogram. FWHM = 2.3548 sigma."""
    from scipy.optimize import curve_fit

    counts = np.asarray(counts, dtype=float)
    edges = np.asarray(edges, dtype=float)
    centers = 0.5 * (edges[:-1] + edges[1:])
    lo_hi = np.vstack([edges[:-1], edges[1:]])
    bw = float(edges[1] - edges[0])
    fw0, mu0, *_ = histogram_fwhm(counts, edges)
    p = np.array([counts.max(), mu0, max(fw0 / FWHM_PER_SIGMA, bw)])
    cov = None
    m = np.ones_like(centers, dtype=bool)
    for _ in range(n_iter):
        m = np.abs(centers - p[1]) <= window * abs(p[2])
        if m.sum() < 4:
            break
        try:
            p, cov = curve_fit(gaussian_binned, lo_hi[:, m], counts[m], p0=p,
                               sigma=np.sqrt(np.maximum(counts[m], 1)), absolute_sigma=True, maxfev=5000)
        except (RuntimeError, ValueError):
            break
    sigma = abs(float(p[2]))
    out = {"fwhm": FWHM_PER_SIGMA * sigma, "peak": float(p[1]), "sigma": sigma, "A": float(p[0]),
           "fwhm_err": None, "chi2_ndf": None, "fit_window": [float(p[1] - window * sigma), float(p[1] + window * sigma)],
           "bin_width": bw, "method": f"bin-integrated gaussian fit +-{window:g} sigma"}
    if cov is not None and np.all(np.isfinite(cov)):
        out["fwhm_err"] = float(FWHM_PER_SIGMA * np.sqrt(cov[2, 2]))
        r = (counts[m] - gaussian_binned(lo_hi[:, m], *p)) / np.sqrt(np.maximum(counts[m], 1))
        out["chi2_ndf"] = float((r ** 2).sum() / max(m.sum() - 3, 1))
    return out


def fwhm_of(values: np.ndarray, reference: np.ndarray | None = None, bin_width: float | None = None,
            window: float = 2.5) -> dict:
    """FWHM of the main line from a Gaussian fit to its histogram (see gaussian_fit_fwhm).
    bin_width None = optimal_bin_width of the values (Shimazaki-Shinomoto), as the dashboard's "auto"."""
    v = values[np.isfinite(values)]
    if len(v) < 10:
        return {"fwhm": None, "peak": None, "n": int(len(v))}
    if bin_width is None:
        bin_width = optimal_bin_width(v)
    bins = auto_bins(v, reference, bin_width)
    counts, edges = np.histogram(v, bins=bins)
    res = gaussian_fit_fwhm(counts, edges, window)
    res.update(n=int(len(v)), std=float(np.std(v)), robust_sigma=robust_sigma(v),
               fwhm_histogram=histogram_fwhm(counts, edges)[0])
    # energy calibration: one point, through zero - the fitted line position is the 122 keV line
    if res.get("peak"):
        ev_per_adc = LINE_ENERGY_KEV * 1e3 / res["peak"]
        res["ev_per_adc"] = ev_per_adc
        res["fwhm_eV"] = res["fwhm"] * ev_per_adc
        res["fwhm_eV_err"] = res["fwhm_err"] * ev_per_adc if res.get("fwhm_err") is not None else None
    return res


def shift_rows(Y: np.ndarray, s: np.ndarray | float) -> np.ndarray:
    """Y(t - s) by linear interpolation, without wrap-around (edge values held). Y: (n,) or (m, n); s: scalar or (m,)."""
    n = Y.shape[-1]
    t = np.arange(n, dtype=np.float64)
    s = np.atleast_1d(np.asarray(s, dtype=np.float64))
    x = np.clip(t[None, :] - s[:, None], 0, n - 1)
    i0 = np.minimum(x.astype(np.int64), n - 2)
    f = x - i0
    if Y.ndim == 1:
        return (1 - f) * Y[i0] + f * Y[i0 + 1]
    return (1 - f) * np.take_along_axis(Y, i0, 1) + f * np.take_along_axis(Y, i0 + 1, 1)


def chunked_median_pulse(traces: np.ndarray, baselines: np.ndarray, block: int = 2048) -> np.ndarray:
    """Sample-by-sample median of all baseline-subtracted traces (column chunks to limit memory)."""
    n = traces.shape[1]
    return np.concatenate([np.median(traces[:, j:j + block] - baselines[:, None], axis=0)
                           for j in range(0, n, block)])


def standard_flags(ds, *, amplitude, chi2, max_resid, shift, max_shift, z_cut=5.0) -> dict:
    """The robust-z-score clean-trace criteria used in exponent_fit_method_2 / fleischmann / zscore_minuit."""
    return {
        "noisy baseline": robust_z(ds.noise_sigma) > z_cut,
        "sloped baseline": np.abs(robust_z(ds.baseline_slope)) > z_cut,
        "pile-up (large positive residual)": robust_z(max_resid) > z_cut,
        "chi2 outlier": robust_z(chi2) > z_cut,
        "amplitude outlier": np.abs(robust_z(amplitude)) > z_cut,
        "shift at edge of scan": np.abs(shift) >= max_shift - 1,
    }


def clean_from_flags(flags: dict, log=print) -> np.ndarray:
    bad = None
    for name, mask in flags.items():
        bad = mask.copy() if bad is None else bad | mask
        log(f"    {name:<36} {int(mask.sum()):6d} traces")
    clean = ~bad
    log(f"    -> {int(clean.sum())} of {len(clean)} traces clean")
    return clean


# ---------------------------------------------------------------- corrections applied to every run
def temperature_valid(ds, max_T_age: float | None = 1e9, T_max_rel_dev: float = 0.25) -> np.ndarray:
    """Traces with a usable T4 reading (see fleichmann_method block 9 for the reasoning)."""
    T4, unc, age = ds.meta["T4"].astype(float), ds.meta["T4_uncertainty"].astype(float), ds.meta["T4dt"].astype(float)
    valid = np.isfinite(unc) & (T4 != 44)
    if valid.sum() == 0:
        return valid
    T_med = np.median(T4[valid])
    valid &= np.abs(T4 / T_med - 1) < T_max_rel_dev
    if max_T_age is not None:
        valid &= age <= max_T_age
    return valid


def drift_correct(amplitude: np.ndarray, clean: np.ndarray) -> tuple[np.ndarray, dict]:
    """Linear drift in event number (dissertation section 7.4.5), fitted on clean traces."""
    event = np.arange(len(amplitude), dtype=float)
    m = clean & np.isfinite(amplitude)
    slope, intercept = np.polyfit(event[m], amplitude[m], 1)
    drift = (intercept + slope * event) / (intercept + slope * event[m].mean())
    return amplitude / drift, {"drift_slope_per_event": float(slope),
                               "drift_total_percent": float(100 * slope * len(amplitude) / intercept)}


def robust_linear_fit(x: np.ndarray, y: np.ndarray, k: float = 4.685, n_iter: int = 100) -> tuple[float, float, np.ndarray]:
    """y = a + b x with Tukey biweight weights (IRLS, start from least squares). Returns a, b, weights (0 = outlier)."""
    X = np.column_stack([np.ones_like(x), x])
    c = np.linalg.lstsq(X, y, rcond=None)[0]
    w = np.ones_like(y)
    for _ in range(n_iter):
        r = y - X @ c
        s = robust_sigma(r)
        if not s > 0:
            break
        u = r / (k * s)
        w = np.where(np.abs(u) < 1, (1 - u ** 2) ** 2, 0.0)
        c_new = np.linalg.lstsq(X * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]
        done = np.allclose(c_new, c, rtol=0, atol=1e-9 * abs(c[0]))
        c = c_new
        if done:
            break
    return float(c[0]), float(c[1]), w


def temperature_correct(ds, amplitude: np.ndarray, clean: np.ndarray, robust: bool = True,
                        **valid_kw) -> tuple[np.ndarray, dict]:
    """A = a + b (T - T_ref) fitted on clean traces with valid T; amplitudes moved to T_ref. NaN where T is unusable.
    robust=True: Tukey biweight fit. ~2% of the clean traces lie 20-80 ADC below the trend and a few T4 readings jump
    far above their neighbours; plain least squares is pulled by them (slope -7.34 instead of -7.73 per 1000 T4 units
    for fleischmann), leaving a residual trend. The stats dict carries "_T_weight" / "_T_valid" (per-trace arrays,
    popped by Run.finalize into columns T_fit_weight / T_valid)."""
    T4 = ds.meta["T4"].astype(float)
    valid = temperature_valid(ds, **valid_kw)
    fit = clean & valid & np.isfinite(amplitude)
    out = np.full_like(amplitude, np.nan, dtype=float)
    if fit.sum() < 20:
        return out, {"temperature_fit": "not enough valid readings"}
    # Reference temperature common to every run (median of all valid readings), so that the temperature-corrected
    # line centres of different methods are comparable. (Was the mean T of each run's own fitted traces, which
    # depends on its clean selection and moved the centres by up to ~8 ADC between methods.)
    T_ref = float(np.median(T4[valid]))
    if robust:
        a, b, w = robust_linear_fit(T4[fit] - T_ref, amplitude[fit])
    else:
        b, a = np.polyfit(T4[fit] - T_ref, amplitude[fit], 1)
        w = np.ones(fit.sum())
    factor = (a + b * (T4 - T_ref)) / a
    out[valid] = amplitude[valid] / factor[valid]
    resid = amplitude[fit] - (a + b * (T4[fit] - T_ref))
    weight = np.full(len(amplitude), np.nan)
    weight[fit] = w
    return out, {"T_ref": float(T_ref), "T_intercept_adc": float(a), "T_slope_adc_per_unit": float(b),
                 "T_rel_slope": float(b / a), "T_fit_method": "Tukey biweight" if robust else "least squares",
                 "n_T_valid": int(valid.sum()), "n_T_fit": int(fit.sum()), "n_T_zero_weight": int(np.sum(w == 0)),
                 "T_resid_robust_sigma_adc": robust_sigma(resid), "T_resid_std_adc": float(resid.std()),
                 "corr_A_T": float(np.corrcoef(amplitude[fit], T4[fit])[0, 1]),
                 "_T_weight": weight, "_T_valid": valid}
