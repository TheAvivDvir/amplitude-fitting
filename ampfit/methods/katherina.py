"""Katherina's method (katherina_method.ipynb, PhD thesis K. von Schoeler ch. 3.2, 3.4, 3.5):
chi^2 vs. median trace -> cut -> template -> A*template(t-s)+c with integer + fractional shift scan,
chi^2-cut G <= g_max, then the thesis' temperature and gain-drift corrections (ampfit/thesis.py)."""
import numpy as np

from .. import thesis
from ..figures import figure, line, points

DESCRIPTION = ("1) Every baseline-subtracted trace is compared with the median trace (A * median); "
               "2) traces with reduced chi^2 <= chi2_threshold are averaged into the template; "
               "3) every trace is fitted with A * template(t - s) + c: integer shifts s scanned in +-max_shift, "
               "then fractional shifts (step frac_step, linear interpolation) within +-1 sample of the best one. "
               "Clean = thesis chi^2-cut G = RSS/(n sigma_px^2) <= g_max. noise_ref='pixel' (thesis): chi^2 uses the "
               "median baseline noise of all traces; 'trace' (notebook): each trace's own baseline noise. frac_step=0: "
               "integer only. corrections='thesis': temperature-corrected = spline of co-triggered T4 readings + linear "
               "fit on the line (hold_off_s<0: scanned), 'T + gain drift' = piecewise-in-time rescaling after it "
               "(drift_dt_s<0: scanned + fitted); 'shared': the corrections of all other methods.")
PARAMS = {"chi2_threshold": 1.05, "max_shift": 50, "frac_step": 0.01, "noise_ref": "pixel", "g_max": 2.0,
          "corrections": "thesis", "line_window_adc": 75.0, "hold_off_s": -1.0, "drift_dt_s": -1.0, "chunk": 1000}


def run(ds, run, chi2_threshold, max_shift, chunk, frac_step=0.01, noise_ref="pixel", g_max=2.0,
        corrections="thesis", line_window_adc=75.0, hold_off_s=-1.0, drift_dt_s=-1.0):
    traces, be, N, n = ds.traces, ds.baseline_end, ds.N, ds.n_samples
    b = ds.baselines
    if noise_ref == "pixel":    # thesis eq. 3.6: one noise level for the whole pixel (median of pre-trigger sigmas)
        noise = np.full(N, np.median(ds.noise_sigma))
    elif noise_ref == "trace":  # original notebook: each trace's own pre-trigger sigma
        noise = ds.noise_sigma
    else:
        raise ValueError(f"noise_ref must be 'pixel' or 'trace', got {noise_ref!r}")
    run.log(f"noise_ref={noise_ref}: chi2 denominator uses "
            + (f"the pixel noise {noise[0]:.3f} ADC" if noise_ref == "pixel" else "each trace's own sigma"))

    # Step 1: chi^2 of every trace vs. A * median trace
    ref = np.concatenate([np.median(traces[:, j:j + 2048] - b[:, None], axis=0) for j in range(0, n, 2048)])
    ref_noise = ref[:be].std()
    A1 = np.empty(N)
    rss1 = np.empty(N)
    for s in range(0, N, chunk):
        X = traces[s:s + chunk] - b[s:s + chunk, None]
        A1[s:s + chunk] = X @ ref / (ref @ ref)
        rss1[s:s + chunk] = ((X - A1[s:s + chunk, None] * ref) ** 2).sum(axis=1)
    chi2_red1 = rss1 / (noise ** 2 + A1 ** 2 * ref_noise ** 2) / (n - 1)
    run.log(f"reduced chi2 vs median trace: min {chi2_red1.min():.3g}, median {np.median(chi2_red1):.3g}, "
            f"max {chi2_red1.max():.3g}")

    # Step 2: cut -> template (ADC counts, baseline-subtracted)
    passes = chi2_red1 <= chi2_threshold
    run.log(f"{passes.sum()} of {N} traces pass the cut (reduced chi2 <= {chi2_threshold:g})")
    template = np.zeros(n)
    for s in range(0, N, chunk):
        m = passes[s:s + chunk]
        template += (traces[s:s + chunk][m] - b[s:s + chunk, None][m]).sum(axis=0)
    template /= passes.sum()
    t_base = template[:be].mean()
    peak_idx = int(np.argmax(np.abs(template - t_base)))
    template_height = template[peak_idx] - t_base
    run.log(f"Template: baseline {t_base:.2f}, peak at sample {peak_idx}, amplitude {template_height:.1f} ADC counts")

    # Step 3: A * template(t - s) + c, integer shifts
    shifts = np.arange(-max_shift, max_shift + 1)
    padded = np.pad(template, max_shift, mode="edge")
    T = np.stack([padded[max_shift - s: max_shift - s + n] for s in shifts])
    S_t, S_tt = T.sum(axis=1), (T ** 2).sum(axis=1)
    S_tn = (T[:-1] * T[1:]).sum(axis=1)  # cross sums of neighbouring shifts, for the interpolated template
    denom = n * S_tt - S_t ** 2
    fr = np.arange(frac_step, 1, frac_step) if frac_step > 0 else np.zeros(0)

    def refine(S_ty, S_y, S_yy, best, rows):
        """Template between shifts a and a+1: (1-f) T_a + f T_(a+1); its sums are combinations of the integer
        ones, so the closed-form fit is exact for every fraction f. Scans [best-1, best+1]."""
        res = [None, None, None, None]
        best_r = np.full(len(rows), np.inf)
        for a in (best - 1, best):
            ok = (a >= 0) & (a + 1 < len(shifts))
            a = np.clip(a, 0, len(shifts) - 2)
            f = np.concatenate([[0.0], fr, [1.0]])[None, :]
            g = 1 - f
            st = g * S_t[a, None] + f * S_t[a + 1, None]
            stt = g ** 2 * S_tt[a, None] + 2 * f * g * S_tn[a, None] + f ** 2 * S_tt[a + 1, None]
            sty = g * S_ty[rows, a][:, None] + f * S_ty[rows, a + 1][:, None]
            Af = (n * sty - st * S_y) / (n * stt - st ** 2)
            cf = (S_y - Af * st) / n
            rf = S_yy - Af * sty - cf * S_y
            rf[~ok] = np.inf
            k = rf.argmin(axis=1)
            rk = rf[rows, k]
            better = rk < best_r
            best_r = np.where(better, rk, best_r)
            cand = (Af[rows, k], cf[rows, k], shifts[a] + f[0, k], rk)
            res = [np.where(better, x, r0) if r0 is not None else x for x, r0 in zip(cand, res)]
        return res
    A, c, sh, rss = np.empty(N), np.empty(N), np.empty(N), np.empty(N)
    for start in range(0, N, chunk):
        y = traces[start:start + chunk]
        S_y = y.sum(axis=1)[:, None]
        S_yy = (y ** 2).sum(axis=1)[:, None]
        S_ty = y @ T.T
        Ai = (n * S_ty - S_t * S_y) / denom
        ci = (S_y - Ai * S_t) / n
        r = S_yy - Ai * S_ty - ci * S_y
        best = r.argmin(axis=1)
        rows = np.arange(len(y))
        sl = slice(start, start + len(y))
        A[sl], c[sl], sh[sl], rss[sl] = Ai[rows, best], ci[rows, best], shifts[best], r[rows, best]
        if frac_step > 0:  # thesis 3.2.1: refine with fractional shifts, linear interpolation between samples
            A[sl], c[sl], sh[sl], rss[sl] = refine(S_ty, S_y, S_yy, best, rows)
    n_edge = int(np.sum(np.abs(sh) == max_shift))
    if n_edge:
        run.log(f"Warning: {n_edge} traces have their best shift at the edge of the window")

    amplitude = A * template_height
    chi2 = rss / noise ** 2
    G = rss / (n * noise ** 2)  # thesis eq. 3.6 (goodness of fit, ~1 for a perfect template fit)
    run.log(f"goodness of fit G = RSS/(N sigma^2): median {np.median(G):.3g}, 5-95% {np.percentile(G, 5):.3g} - "
            f"{np.percentile(G, 95):.3g}; shifts: median {np.median(sh):.3f}, robust spread "
            f"{1.4826 * np.median(np.abs(sh - np.median(sh))):.3f} samples")
    clean = G <= g_max  # thesis 3.2.2: "chi^2-cut" 0 <= G <= 2 selects the well-matched x-ray events
    run.log(f"chi2-cut G <= {g_max:g}: {clean.sum()} of {N} traces")
    run.set_columns(amplitude=amplitude, clean=clean, chi2=chi2, A=A, c=c, shift=sh, chi2_red_vs_median=chi2_red1,
                    G=G, template_trace=passes)
    run.set_flags({"chi2 vs median trace above threshold (not in template)": ~passes, f"G above {g_max:g}": ~clean,
                   "shift at edge of scan": np.abs(sh) == max_shift})
    run.set_model("template", template=template)
    run.add_stats(ndf=n - 3, template_height_adc=float(template_height), n_pass_cut=int(passes.sum()),
                  noise_ref=noise_ref, frac_step=frac_step, G_median=float(np.median(G)), n_G_cut=int(clean.sum()))

    if corrections == "thesis":
        run.log("Thesis corrections (temperature: ch. 3.4, gain drift: ch. 3.5 / A.6):")
        Ac, Af, cols, st, scans = thesis.corrections(ds.meta, amplitude, G, line_window_adc, hold_off_s, drift_dt_s,
                                                     log=run.log)
        run.set_columns(amplitude_temp=Ac, amplitude_final=Af, **cols)
        run.add_stats(**st)
        run.log(f"temperature: {st['n_T_nodes']} readings, fit on {st['n_T_fit']} line events, A = {st['T_c0']:.1f} "
                f"+ {st['T_c1']:.5f} T (corr {st['T_corr']:.2f}); {st['n_T_corrected']} traces corrected; "
                f"gain drift interval {st['gain_drift_interval_s']:.0f} s")
        if "hold_off" in scans:
            h = np.array([r[:3] for r in scans["hold_off"]], float)
            run.add_figure("thesis_hold_off_scan", figure(
                [line(h[:, 0], h[:, 1], "T-corrected FWHM", mode="lines+markers",
                      error_y={"type": "data", "array": h[:, 2].tolist()})],
                title=f"Temperature correction: hold-off scan (thesis fig. 3.14a) · chosen {st['T_hold_off_s']} s",
                x="Hold-off after an earlier event of this pixel (s)", y="FWHM at 122 keV (eV)"))
        ts = ds.meta["Timestamp"].astype(float) * 1e-9
        Tt = cols["T_thesis"]
        ok = np.isfinite(Tt)
        own = ok & (ds.meta["T4dt"].astype(float) < 1e6)
        run.add_figure("thesis_temperature", figure(
            [points(ts[ok], Tt[ok], "T at each event (spline)", size=2),
             points(ts[own], ds.meta["T4"].astype(float)[own], "co-triggered readings", size=2)],
            title="Temperature information vs. time (thesis fig. 3.13)", x="Time (s)", y="T4 (file units)"))
        fit = cols["T_fit_weight"] > 0
        xx = np.linspace(np.nanpercentile(Tt[fit], 0.5), np.nanpercentile(Tt[fit], 99.5), 50)
        run.add_figure("thesis_temperature_fit", figure(
            [points(Tt[fit], amplitude[fit], "line events", size=2),
             line(xx, st["T_c0"] + st["T_c1"] * xx, "linear fit", width=2)],
            title="Raw amplitude vs. temperature, line events (thesis fig. 3.14b)", x="Temperature T4 (file units)",
            y="Raw amplitude (ADC)"))
        for name, fig in thesis.gain_drift_figures(ts, Ac, Af, st, scans):
            run.add_figure(name, fig)
    elif corrections != "shared":
        raise ValueError(f"corrections must be 'thesis' or 'shared', got {corrections!r}")

    srt = np.sort(chi2_red1)
    run.add_figure("chi2_cumulative", figure(
        [line(srt, np.arange(1, N + 1), "traces")], title="# traces with reduced chi^2 <= threshold (vs. A * median)",
        x="Reduced chi^2 threshold", y="# traces", logx=True,
        shapes=[{"type": "line", "x0": chi2_threshold, "x1": chi2_threshold, "yref": "paper", "y0": 0, "y1": 1,
                 "line": {"dash": "dash", "color": "red"}}]))
    t = ds.t
    run.add_figure("template", figure(
        [line(t, template, f"template (average of {passes.sum()} traces)")],
        title=f"Template, height {template_height:.1f} ADC", x="Sample index", y="ADC counts (baseline-subtracted)"))
