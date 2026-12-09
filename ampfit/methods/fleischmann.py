"""Optimal filter (fleichmann_method.ipynb; A. Fleischmann, dissertation 2003, sections 5.2.2 and 7.3.2)."""
import time

import numpy as np
from numpy.fft import irfft, rfft

from ..common import chunked_median_pulse, clean_from_flags, shift_rows, standard_flags
from ..figures import figure, line

DESCRIPTION = ("Optimal filter: template (Musterpuls) = average of clean traces, noise spectrum from the pulse-free "
               "pre-trigger region of clean traces (noise_source='pretrigger', default) or from clean-trace residuals "
               "(noise_source='residuals', the notebook's choice), filter g_k ~ p_k* / n_k^2. The maximum of the filtered signal (parabola vertex over lags "
               "+-max_shift) is the amplitude. Template and noise spectrum are rebuilt until the clean set is stable. "
               "Round 0 uses the median pulse and white noise. edge='detrend' (default) removes the trace-end-to-start jump "
               "the DFT sees, by subtracting a straight line from trace and template. gain_drift='thesis' (default): after the "
               "temperature correction, K. von Schoeler's gain-drift correction (piecewise in time, interval from a scan; "
               "drift_dt_s<0 = scan) -> 'T + gain drift'.")
PARAMS = {"max_shift": 50, "z_cut": 5.0, "n_iter_max": 4, "stable_fraction": 0.002, "chunk": 500,
          "noise_source": "pretrigger", "noise_lowf": "powerlaw", "edge": "detrend",
          "gain_drift": "thesis", "drift_dt_s": -1.0}
# edge: the DFT joins the trace's end to its start. The pulse has not decayed by the end (~29% of the peak), so there is
#   a jump of ~0.29 A at the join, in the trace and in the template; it pins the shift at lag 0 (2026-12-09).
#   "detrend" (default since 2026-12-09: 42.2 vs 45.6 eV T-corrected) = subtract from trace and template the straight line through the
#   mean of their first and last EDGE_AVG samples before filtering (removes the jump; the fit and chi2 use the same);
#   "wrap" = as the notebook (jump kept).
EDGE_AVG = 32
# noise_source: "pretrigger" = Welch/Hann periodogram of samples 0..baseline_end (no pulse there) of clean traces,
#   interpolated to the full-trace frequency grid - stationary noise, as Fleischmann's Ruhesignale (sec. 7.3.2).
#   "residuals" = |trace - A p|^2 of clean traces (the notebook). Residuals also contain trace-to-trace pulse-shape
#   variation (it changes with temperature), which is not noise: the filter then down-weights exactly the
#   low frequencies where the pulse is (2026-11-30: 66 eV vs 46 eV temperature-corrected).
# noise_lowf: frequencies below 1/baseline_end are not covered by the pre-trigger window: "powerlaw" extrapolates
#   the lowest pre-trigger bins with a power law, "const" holds the lowest bin.


def pretrigger_psd(ds, mask, lowf="powerlaw", block=1000):
    """Noise spectrum J_k (same normalisation as |rfft|^2 of a full trace) from the pre-trigger samples."""
    n, L = ds.n_samples, ds.baseline_end
    win = np.hanning(L)
    acc = np.zeros(L // 2 + 1)
    idx_all = np.flatnonzero(mask)
    for start in range(0, len(idx_all), block):
        idx = idx_all[start:start + block]
        x = np.asarray(ds.traces[idx, :L], dtype=np.float64)
        x -= x.mean(axis=1, keepdims=True)
        acc += (np.abs(rfft(x * win, axis=1)) ** 2).sum(axis=0)
    S = acc / len(idx_all) / np.sum(win ** 2)          # two-sided PSD per sample (white noise: sigma^2)
    fL, fn = np.arange(L // 2 + 1) / L, np.arange(n // 2 + 1) / n
    out = np.exp(np.interp(np.log(np.maximum(fn, 1e-12)), np.log(fL[1:]), np.log(S[1:])))
    if lowf == "powerlaw":
        k = slice(1, 8)
        a, b = np.polyfit(np.log(fL[k]), np.log(S[k]), 1)
        lo = fn < fL[1]
        out[lo] = np.exp(b + a * np.log(np.maximum(fn[lo], fn[1])))
    return n * out


def remove_edge_jump(Y, k=EDGE_AVG):
    """Subtract the straight line through the means of the first and last k samples (rows of Y, or a 1-d array)."""
    Y = np.asarray(Y, dtype=np.float64)
    n = Y.shape[-1]
    a = Y[..., :k].mean(axis=-1, keepdims=True)
    b = Y[..., -k:].mean(axis=-1, keepdims=True)
    x = (np.arange(n) - (k - 1) / 2) / (n - k)
    return Y - a - (b - a) * x


def run(ds, run, max_shift, z_cut, n_iter_max, stable_fraction, chunk, noise_source, noise_lowf, edge="detrend",
        gain_drift="thesis", drift_dt_s=-1.0):
    if gain_drift not in ("thesis", "none"):
        raise ValueError(f"gain_drift must be 'thesis' or 'none', got {gain_drift!r}")
    # thesis ch. 3.5 gain drift is applied in Run.finalize, after the temperature correction
    run.add_stats(gain_drift=gain_drift, gain_drift_dt_param=float(drift_dt_s))
    traces, baselines, N, n, be = ds.traces, ds.baselines, ds.N, ds.n_samples, ds.baseline_end
    n_freq = n // 2 + 1
    w_bins = np.full(n_freq, 2.0)
    w_bins[0] = 0.0
    w_bins[-1] = 1.0 if n % 2 == 0 else 2.0
    lags = np.arange(-max_shift, max_shift + 1)
    if edge not in ("wrap", "detrend"):
        raise ValueError(f"edge must be 'wrap' or 'detrend', not {edge!r}")
    prep = remove_edge_jump if edge == "detrend" else (lambda Y: Y)

    def filter_parts(p, J):
        P = rfft(prep(p))
        J = J.copy()
        J[0] = J[1] if J[0] <= 0 else J[0]
        phi = np.conj(P) / J
        phi[0] = 0.0
        return P, J, phi, np.sum(w_bins * np.abs(P) ** 2 / J)

    def optimal_filter(p, J):
        P, J, phi, norm = filter_parts(p, J)
        out = np.zeros(N, dtype=[("A", "f8"), ("shift", "f8"), ("chi2", "f8"), ("max_resid", "f8")])
        for start in range(0, N, chunk):
            sl = slice(start, min(start + chunk, N))
            E = rfft(prep(traces[sl] - baselines[sl, None]), axis=1)
            filt = irfft(E * phi, n, axis=1) * n / norm
            cand = filt[:, lags % n]
            rows = np.arange(cand.shape[0])
            b = np.clip(cand.argmax(axis=1), 1, len(lags) - 2)
            ym, y0, yp = cand[rows, b - 1], cand[rows, b], cand[rows, b + 1]
            curv = ym - 2 * y0 + yp
            ok = curv < 0
            c_safe = np.where(ok, curv, -1.0)
            delta = np.clip(np.where(ok, 0.5 * (ym - yp) / c_safe, 0.0), -1, 1)
            A = np.where(ok, y0 - (yp - ym) ** 2 / (8 * c_safe), y0)
            s = lags[b] + delta
            R = E - A[:, None] * rfft(prep(shift_rows(p, s)), axis=1)
            out["A"][sl], out["shift"][sl] = A, s
            out["chi2"][sl] = (w_bins * np.abs(R) ** 2 / J).sum(axis=1)
            R[:, 0] = 0.0
            out["max_resid"][sl] = irfft(R, n, axis=1).max(axis=1)
        return out

    def residual_psd(p, fp, mask):
        acc = np.zeros(n_freq)
        idx_all = np.flatnonzero(mask)
        for start in range(0, len(idx_all), chunk):
            idx = idx_all[start:start + chunk]
            R = rfft(traces[idx] - baselines[idx, None], axis=1) \
                - fp["A"][idx, None] * rfft(shift_rows(p, fp["shift"][idx]), axis=1)
            acc += (np.abs(R) ** 2).sum(axis=0)
        return acc / len(idx_all)

    def build_template(fp, mask):
        acc = np.zeros(n)
        idx_all = np.flatnonzero(mask)
        for start in range(0, len(idx_all), chunk):
            idx = idx_all[start:start + chunk]
            acc += shift_rows(traces[idx] - baselines[idx, None], -fp["shift"][idx]).sum(axis=0)
        tmpl = acc / len(idx_all)
        return tmpl - tmpl[:be].mean()

    median_pulse = chunked_median_pulse(traces, baselines)
    median_pulse -= median_pulse[:be].mean()
    p = median_pulse / median_pulse.max()
    template_amplitude = median_pulse.max()
    J = np.full(n_freq, n * np.median(ds.noise_sigma) ** 2)

    clean_prev = None
    for it in range(n_iter_max + 1):
        t0 = time.time()
        fp = optimal_filter(p, J)
        run.log(f"Round {it}: optimal filter on {N} traces in {time.time() - t0:.0f} s "
                f"({'white noise' if it == 0 else 'noise spectrum from ' + noise_source}); clean selection:")
        flags = standard_flags(ds, amplitude=fp["A"], chi2=fp["chi2"], max_resid=fp["max_resid"],
                               shift=fp["shift"], max_shift=max_shift, z_cut=z_cut)
        clean = clean_from_flags(flags, run.log)
        n_changed = N if clean_prev is None else int(np.sum(clean != clean_prev))
        if clean_prev is not None:
            run.log(f"    {n_changed} traces changed status since the previous round")
        if (clean_prev is not None and n_changed < stable_fraction * N) or it == n_iter_max:
            break
        clean_prev = clean
        template_adc = build_template(fp, clean)
        template_amplitude = template_adc.max()
        p = template_adc / template_amplitude
        if noise_source == "residuals":
            J = residual_psd(p, optimal_filter(p, J), clean)
        else:
            J = pretrigger_psd(ds, clean, noise_lowf)
        run.log(f"    new template from {clean.sum()} clean traces (peak {template_amplitude:.1f} ADC), new noise spectrum")

    P, J_used, phi, filter_norm = filter_parts(p, J)
    ndf = n - 3
    fwhm_expected = 2.3548 / np.sqrt(filter_norm)
    run.log(f"Final: {clean.sum()} clean; median reduced chi2 clean {np.median(fp['chi2'][clean]) / ndf:.3g}; "
            f"expected FWHM from noise spectrum (eq. 5.27) {fwhm_expected:.2f} ADC")

    run.set_columns(amplitude=fp["A"], clean=clean, chi2=fp["chi2"], A=fp["A"], c=baselines, shift=fp["shift"],
                    max_resid=fp["max_resid"])
    run.set_flags(flags)
    run.set_model("template", template=p)  # fit_i = baseline_i + A_i * p(t - shift_i)
    run.add_stats(ndf=ndf, fwhm_expected_adc=float(fwhm_expected), template_amplitude_adc=float(template_amplitude),
                  noise_source=noise_source, edge=edge)
    J_other = residual_psd(p, fp, clean) if noise_source != "residuals" else pretrigger_psd(ds, clean, noise_lowf)

    t = ds.t
    k = np.arange(1, n_freq)
    run.add_figure("template", figure([line(t, p * template_amplitude, "Musterpuls")],
                                      title=f"Template (Musterpuls), peak {template_amplitude:.1f} ADC",
                                      x="Sample index", y="ADC counts"))
    run.add_figure("spectra", figure(
        [line(k, np.sqrt(J_used[1:]), f"noise used ({noise_source})"),
         line(k, np.sqrt(J_other[1:]), "residuals of clean traces" if noise_source != "residuals" else "pre-trigger noise",
              dash="dot"),
         line(k, np.abs(P[1:]) * template_amplitude, "template")],
        title="Amplitude spectra", x="Frequency bin k (1 bin = 1 / trace length)", y="|DFT| (ADC counts)",
        logx=True, logy=True))
    run.add_figure("snr", figure(
        [line(k, np.abs(P[1:]) ** 2 / J_used[1:] * template_amplitude ** 2, "SNR")],
        title="Signal-to-noise ratio per frequency (filter weights)", x="Frequency bin k", y="|p_k|^2 / n_k^2",
        logx=True, logy=True))
    g = np.fft.fftshift(irfft(phi, n) * n / filter_norm)
    lag_axis = np.arange(n) - n // 2
    z = slice(n // 2 - 1500, n // 2 + 1500)
    run.add_figure("filter", figure([line(lag_axis[z], g[z], "g")], title="Optimal filter in the time domain",
                                    x="Sample (relative)", y="g"))
