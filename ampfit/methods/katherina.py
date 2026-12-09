"""Katherina's method (katherina_method.ipynb): chi^2 vs. median trace -> cut -> template -> A*template(t-s)+c."""
import numpy as np

from ..figures import figure, line

DESCRIPTION = ("1) Every baseline-subtracted trace is compared with the median trace (A * median); "
               "2) traces with reduced chi^2 <= chi2_threshold are averaged into the template; "
               "3) every trace is fitted with A * template(t - s) + c, integer shifts s scanned in +-max_shift. "
               "Clean = passes the chi^2 cut of step 2.")
PARAMS = {"chi2_threshold": 1.05, "max_shift": 50, "chunk": 1000}


def run(ds, run, chi2_threshold, max_shift, chunk):
    traces, be, N, n = ds.traces, ds.baseline_end, ds.N, ds.n_samples
    b, noise = ds.baselines, ds.noise_sigma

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
    denom = n * S_tt - S_t ** 2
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
    n_edge = int(np.sum(np.abs(sh) == max_shift))
    if n_edge:
        run.log(f"Warning: {n_edge} traces have their best shift at the edge of the window")

    amplitude = A * template_height
    chi2 = rss / noise ** 2
    run.set_columns(amplitude=amplitude, clean=passes, chi2=chi2, A=A, c=c, shift=sh, chi2_red_vs_median=chi2_red1)
    run.set_flags({"chi2 vs median trace above threshold": ~passes, "shift at edge of scan": np.abs(sh) == max_shift})
    run.set_model("template", template=template)
    run.add_stats(ndf=n - 3, template_height_adc=float(template_height), n_pass_cut=int(passes.sum()))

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
