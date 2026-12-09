"""Exponent fit method 2 (exponent_fit_method_2.ipynb): fixed pulse shape, 3-parameter fit per trace."""
import numpy as np

from ..figures import figure, line
from . import _shape

DESCRIPTION = ("Fit the pulse model once to the median pulse, then fit every trace with the shape frozen: "
               "y = c + A * S(t - t0 - s) (A = amplitude, S has unit peak). Robust-z-score clean selection; the "
               "shape is rebuilt from the aligned clean traces until the clean set is stable.")
PARAMS = {"shape_model": "full", "max_shift": 50, "z_cut": 5.0, "n_iter_max": 4, "stable_fraction": 0.002,
          "t0_window": 200}


def run(ds, run, shape_model, max_shift, z_cut, n_iter_max, stable_fraction, t0_window):
    t = ds.t
    median_pulse, p_shape = _shape.median_pulse_start(ds, shape_model, t0_window, run.log)
    p_shape, S, fp, chi2, clean, flags = _shape.iterate_clean(
        ds, p_shape, shape_model, max_shift, z_cut, n_iter_max, stable_fraction, t0_window, run.log)

    template = _shape.build_template(ds, fp, clean)
    M = S(t - p_shape[0])
    n = ds.n_samples
    tmpl_A = (n * (M @ template) - M.sum() * template.sum()) / (n * (M @ M) - M.sum() ** 2)
    tmpl_c = (template.sum() - tmpl_A * M.sum()) / n
    ndf = n - 3
    run.log(f"Final template: {clean.sum()} clean traces, amplitude {tmpl_A:.2f} ADC; "
            f"median reduced chi2 {np.median(chi2) / ndf:.3g}")

    run.set_columns(amplitude=fp["A"], clean=clean, chi2=chi2, A=fp["A"], c=fp["c"], shift=fp["shift"],
                    rss=fp["rss"], max_resid=fp["max_resid"])
    run.set_flags(flags)
    run.set_model("template", template=M)  # fit_i = c_i + A_i * S(t - t0 - shift_i)
    names = ["t0", "A0", "c"] + _shape.SHAPES[shape_model][1]
    run.add_stats(ndf=ndf, template_amplitude_adc=float(tmpl_A),
                  shape_params={k: float(v) for k, v in zip(names, p_shape)})

    resid = template - (tmpl_c + tmpl_A * M)
    run.add_figure("template_vs_model", figure(
        [line(t, template, f"average of {clean.sum()} aligned clean traces"),
         line(t, tmpl_c + tmpl_A * M, f"template model ({shape_model})", dash="dot")],
        title="Final template and template model", x="Sample index", y="ADC counts"))
    run.add_figure("template_residual", figure(
        [line(t, resid, "template - model")],
        title=f"Template residual, RMS {resid.std():.3f} ADC (structure = shape the model misses)",
        x="Sample index", y="ADC counts"))
