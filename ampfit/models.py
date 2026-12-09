"""Pulse-shape models, and reconstruction of a run's fit for one trace (used by the dashboard).

A run stores its fit model in model.npz with a `kind`:
  "template"      fit_i(t) = c_i + A_i * template(t - shift_i)        per-trace columns: A, c, shift
  "function"      fit_i(t) = FUNCTIONS[name](t, *params_i)            per-trace columns: p:<param name>
  "baseline_peak" a flat baseline plus the peak sample                per-trace columns: baseline, peak_sample, peak
"""
from __future__ import annotations

import numpy as np

from .common import shift_rows


def shape_full(dt, tau_r, a1, tau_1, tau_2, beta):
    """Developer's model with continuity enforced (a2 = 1 - a1): exactly 0 at dt = 0."""
    return -np.exp(-dt / tau_r) + a1 * np.exp(-dt / tau_1) + (1 - a1) * np.exp(-(dt / tau_2) ** beta)


def shape_stretched(dt, tau_r, tau_1, beta):
    return np.exp(-(dt / tau_1) ** beta) - np.exp(-dt / tau_r)


SHAPES = {"full": (shape_full, ["tau_r", "a1", "tau_1", "tau_2", "beta"]),
          "stretched": (shape_stretched, ["tau_r", "tau_1", "beta"])}
SHAPE_BOUNDS = {"full": ([1, 0.0, 1, 1, 0.3], [1e5, 1.0, 1e6, 1e6, 3.0]),
                "stretched": ([1, 1, 0.3], [1e5, 1e6, 3.0])}


def stretched_pulse(t, t0, A0, tau_r, tau_1, beta, c):
    """exponent_fit_method: c + theta(t-t0) A0 [exp(-((t-t0)/tau_1)^beta) - exp(-(t-t0)/tau_r)]."""
    dt = np.clip(t - t0, 0.0, None)
    return c + np.where(t >= t0, A0 * shape_stretched(dt, tau_r, tau_1, beta), 0.0)


def full_model(t, t0, A0, c, tau_r, a1, tau_1, tau_2, beta):
    """zscore_minuit_method: c + A0 * shape_full(t - t0) (shape is 0 at t0, so clipping gives the theta)."""
    return c + A0 * shape_full(np.clip(t - t0, 0.0, None), tau_r, a1, tau_1, tau_2, beta)


FUNCTIONS = {"stretched_pulse": stretched_pulse, "full_model": full_model}


def reconstruct_fit(model: dict, row: dict, n_samples: int) -> dict:
    """Fit curve for one trace. model: contents of model.npz; row: that trace's per-trace values.
    Returns {"fit": array or None, "markers": [(x, y, label), ...]}."""
    kind = str(model["kind"])
    t = np.arange(n_samples, dtype=np.float64)
    if kind == "template":
        tmpl = np.asarray(model["template"], dtype=float)
        fit = row["c"] + row["A"] * shift_rows(tmpl, row.get("shift", 0.0))[0]
        return {"fit": fit, "markers": []}
    if kind == "function":
        names = [str(x) for x in model["param_names"]]
        p = [row[f"p:{k}"] for k in names]
        if not np.all(np.isfinite(p)):
            return {"fit": None, "markers": []}
        return {"fit": FUNCTIONS[str(model["name"])](t, *p), "markers": []}
    if kind == "baseline_peak":
        fit = np.full(n_samples, np.nan)
        fit[: int(model["baseline_end"])] = row["baseline"]
        return {"fit": fit, "markers": [(float(row["peak_sample"]), float(row["peak"]), "peak")]}
    return {"fit": None, "markers": []}
