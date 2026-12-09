"""Amplitude-extraction methods. Each module defines:

    DESCRIPTION : str            one-paragraph description (shown in the dashboard)
    PARAMS      : dict           default parameters (overridable from the CLI: --set key=value)
    run(ds, run, **params)       fills the Run (columns, flags, model, figures, stats)

Required per-trace columns: "amplitude" (ADC counts, peak height above baseline) and "clean" (bool).
Recommended: "chi2" (+ stats ndf), flags via run.set_flags, a fit model via run.set_model.
To add a method: create a module here and add it to METHODS below.
"""
from importlib import import_module

METHODS = {
    "baseline": "baseline",
    "katherina": "katherina",
    "exponent_fit": "exponent_fit",
    "exponent_fit_2": "exponent_fit_2",
    "fleischmann": "fleischmann",
    "zscore_minuit": "zscore_minuit",
}


def get(name: str):
    if name not in METHODS:
        raise SystemExit(f"Unknown method '{name}'. Available: {', '.join(METHODS)}")
    return import_module(f"{__name__}.{METHODS[name]}")
