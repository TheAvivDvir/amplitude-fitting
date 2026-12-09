"""Tiny helpers that build Plotly figure dicts (no plotly Python package needed).

Use with Run.add_figure(name, fig). Example:
    fig = figure([line(t, template, "template"), line(t, model, "model", dash="dot")],
                 title="Template", x="Sample index", y="ADC counts")
    run.add_figure("template", fig)
Any valid Plotly.js figure dict works too: {"data": [...], "layout": {...}}.
"""
from __future__ import annotations

import numpy as np


def _arr(a, max_points: int | None = None):
    a = np.asarray(a, dtype=float)
    if max_points and a.size > max_points:
        a = a[:: int(np.ceil(a.size / max_points))]
    return a


def line(x, y, name: str = "", dash: str | None = None, width: float = 1.2, max_points: int | None = None, **kw):
    tr = {"type": "scattergl", "mode": "lines", "x": _arr(x, max_points), "y": _arr(y, max_points),
          "name": name, "line": {"width": width}}
    if dash:
        tr["line"]["dash"] = dash
    tr.update(kw)
    return tr


def points(x, y, name: str = "", size: float = 3, max_points: int | None = None, **kw):
    tr = {"type": "scattergl", "mode": "markers", "x": _arr(x, max_points), "y": _arr(y, max_points),
          "name": name, "marker": {"size": size}}
    tr.update(kw)
    return tr


def figure(traces: list, title: str = "", x: str = "", y: str = "", logx: bool = False, logy: bool = False,
           note: str | None = None, wide: bool = False, **layout):
    lay = {"title": {"text": title}, "xaxis": {"title": {"text": x}, "type": "log" if logx else "linear"},
           "yaxis": {"title": {"text": y}, "type": "log" if logy else "linear"}}
    lay.update(layout)
    fig = {"data": traces, "layout": lay}
    if note:
        fig["note"] = note  # shown under the plot in the dashboard
    if wide:
        fig["wide"] = True  # spans the full width in "Method plots"
    return fig
