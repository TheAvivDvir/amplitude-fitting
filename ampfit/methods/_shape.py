"""Fixed-shape machinery shared by exponent_fit_2 and zscore_minuit (blocks 2-5 of those notebooks)."""
import time

import numpy as np
from scipy.optimize import brentq, curve_fit

from ..common import clean_from_flags, standard_flags
from ..models import SHAPE_BOUNDS, SHAPES


def template_model(name):
    shape = SHAPES[name][0]

    def model(t, t0, A0, c, *sp):
        dt = np.clip(t - t0, 0.0, None)
        return c + np.where(t >= t0, A0 * shape(dt, *sp), 0.0)
    return model


def fit_shape(t, pulse, name, p0, t0_window):
    lo_s, hi_s = SHAPE_BOUNDS[name]
    lower = np.array([p0[0] - t0_window, 0, -np.inf] + lo_s, dtype=float)
    upper = np.array([p0[0] + t0_window, np.inf, np.inf] + hi_s, dtype=float)
    p0 = np.clip(np.asarray(p0, dtype=float), lower, upper)
    popt, _ = curve_fit(template_model(name), t, pulse, p0=p0, bounds=(lower, upper), maxfev=50000)
    return popt


def shape_str(name, p):
    names = ["t0", "A0", "c"] + SHAPES[name][1]
    return "  " + ", ".join(f"{k} = {v:.5g}" for k, v in zip(names, p))


def make_unit_shape(name, shape_params, n_samples):
    shape = SHAPES[name][0]
    peak = shape(np.arange(0, n_samples, 0.05), *shape_params).max()

    def S(dt):
        return np.where(dt > 0, shape(np.clip(dt, 0.0, None), *shape_params), 0.0) / peak
    return S


def fit_traces(ds, S, t0_tmpl, max_shift, chunk=500):
    """y(t) = c + A * S(t - t0_tmpl - s): closed-form A, c per integer shift, parabola refinement of s."""
    traces, baselines, N, n, t = ds.traces, ds.baselines, ds.N, ds.n_samples, ds.t
    shifts = np.arange(-max_shift, max_shift + 1)
    T = np.stack([S(t - t0_tmpl - s) for s in shifts])
    S_t, S_tt = T.sum(axis=1), (T ** 2).sum(axis=1)
    denom = n * S_tt - S_t ** 2
    out = np.zeros(N, dtype=[("A", "f8"), ("c", "f8"), ("shift", "f8"), ("rss", "f8"), ("max_resid", "f8")])
    for start in range(0, N, chunk):
        sl = slice(start, min(start + chunk, N))
        y = traces[sl] - baselines[sl, None]
        S_y = y.sum(axis=1)
        S_yy = (y ** 2).sum(axis=1)
        S_ty = y @ T.T
        A = (n * S_ty - S_t * S_y[:, None]) / denom
        c = (S_y[:, None] - A * S_t) / n
        rss = S_yy[:, None] - A * S_ty - c * S_y[:, None]
        rows = np.arange(len(y))
        b = np.clip(rss.argmin(axis=1), 1, len(shifts) - 2)
        r_m, r_0, r_p = rss[rows, b - 1], rss[rows, b], rss[rows, b + 1]
        curv = r_m - 2 * r_0 + r_p
        delta = np.clip(np.where(curv > 0, 0.5 * (r_m - r_p) / np.where(curv > 0, curv, 1), 0.0), -1, 1)
        s_ref = shifts[b] + delta
        M = S(t[None, :] - t0_tmpl - s_ref[:, None])
        m_t, m_tt, m_ty = M.sum(axis=1), (M ** 2).sum(axis=1), (M * y).sum(axis=1)
        A_r = (n * m_ty - m_t * S_y) / (n * m_tt - m_t ** 2)
        c_r = (S_y - A_r * m_t) / n
        resid = y - c_r[:, None] - A_r[:, None] * M
        out["A"][sl] = A_r
        out["c"][sl] = c_r + baselines[sl]
        out["shift"][sl] = s_ref
        out["rss"][sl] = (resid ** 2).sum(axis=1)
        out["max_resid"][sl] = resid.max(axis=1)
    return out


def build_template(ds, fp, clean):
    t = ds.t
    acc = np.zeros(ds.n_samples)
    idx = np.flatnonzero(clean)
    for k in idx:
        acc += np.interp(t + fp["shift"][k], t, ds.traces[k] - fp["c"][k])
    return acc / len(idx)


def median_pulse_start(ds, shape_model, t0_window, log):
    """Round 0: fit the shape model to the median pulse (block 4)."""
    from ..common import chunked_median_pulse
    t, n = ds.t, ds.n_samples
    median_pulse = chunked_median_pulse(ds.traces, ds.baselines)
    k_max = int(median_pulse.argmax())
    H = median_pulse[k_max]
    onset = int(np.argmax(median_pulse > 0.02 * H))
    t_peak = k_max - onset
    tail = slice(min(k_max + 2 * t_peak, n - 100), n)
    tail_ok = median_pulse[tail] > 0
    tau_1_0 = -1.0 / np.polyfit(t[tail][tail_ok], np.log(median_pulse[tail][tail_ok]), 1)[0]
    tau_r_0 = brentq(lambda tr: tr * tau_1_0 / (tau_1_0 - tr) * np.log(tau_1_0 / tr) - t_peak,
                     1e-3 * t_peak, min(t_peak, 0.999 * tau_1_0))
    A0_0 = H / (np.exp(-t_peak / tau_1_0) - np.exp(-t_peak / tau_r_0))
    log(f"Starting values: onset {onset}, t_peak {t_peak}, tau_r {tau_r_0:.1f}, tau_1 {tau_1_0:.1f}, A0 {A0_0:.4g}")
    p_str = fit_shape(t, median_pulse, "stretched", [onset, A0_0, 0.0, tau_r_0, tau_1_0, 1.0], t0_window)
    log("Stretched model fit to the median pulse:\n" + shape_str("stretched", p_str))
    if shape_model == "full":
        t0_s, A0_s, c_s, tr_s, t1_s, b_s = p_str
        p_shape = fit_shape(t, median_pulse, "full", [t0_s, A0_s, c_s, tr_s, 0.2, t1_s / 3, t1_s, b_s], t0_window)
        log("Full model fit to the median pulse:\n" + shape_str("full", p_shape))
    else:
        p_shape = p_str
    return median_pulse, p_shape


def iterate_clean(ds, p_shape, shape_model, max_shift, z_cut, n_iter_max, stable_fraction, t0_window, log):
    """Block 5: fixed-shape fit of all traces, clean selection, rebuild the shape from clean traces, repeat."""
    N = ds.N
    clean_prev = None
    for it in range(n_iter_max + 1):
        t_start = time.time()
        S = make_unit_shape(shape_model, p_shape[3:], ds.n_samples)
        fp = fit_traces(ds, S, p_shape[0], max_shift)
        chi2 = fp["rss"] / ds.noise_sigma ** 2
        log(f"Round {it}: fitted {N} traces with 3 parameters in {time.time() - t_start:.0f} s; clean selection:")
        flags = standard_flags(ds, amplitude=fp["A"], chi2=chi2, max_resid=fp["max_resid"], shift=fp["shift"],
                               max_shift=max_shift, z_cut=z_cut)
        clean = clean_from_flags(flags, log)
        n_changed = N if clean_prev is None else int(np.sum(clean != clean_prev))
        if clean_prev is not None:
            log(f"    {n_changed} traces changed status since the previous round")
        if (clean_prev is not None and n_changed < stable_fraction * N) or it == n_iter_max:
            break
        clean_prev = clean
        template = build_template(ds, fp, clean)
        p_shape = fit_shape(ds.t, template, shape_model, p_shape, t0_window)
        log(f"    shape refitted to the average of {clean.sum()} aligned clean traces:\n" + shape_str(shape_model, p_shape))
    return p_shape, S, fp, chi2, clean, flags
