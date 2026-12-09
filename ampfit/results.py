"""Results store. Every method run (or ad-hoc analysis) is a folder in results/ that the dashboard reads:

results/<run_id>/
    summary.json     method, params, status, stats (FWHM etc.), created, runtime
    per_trace.npz    one array per column, length N (amplitude in ADC counts, chi2, clean, flag:*, ...)
    model.npz        how to reconstruct the fit of a trace (see models.reconstruct_fit)
    figures/*.json   extra Plotly figures ({"data": [...], "layout": {...}}), shown in the "Method plots" tab
    log.txt          everything the run printed
    notes.md         free text (Claude's interpretation of the run), shown in the "Notes" tab
"""
from __future__ import annotations

import datetime as _dt
import json
import os
import re
import time
from pathlib import Path

import numpy as np

from .common import drift_correct, fwhm_of, temperature_correct
from .data import PROJECT_DIR

RESULTS_DIR = PROJECT_DIR / "results"


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return _jsonable(x.tolist())
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, Path):
        return str(x)
    return x


def fwhm_stats(cols: dict, clean: np.ndarray | None = None) -> dict:
    """FWHM (bin-integrated Gaussian fit, automatic bin width) of raw / drift- / temperature-corrected amplitudes, ALL traces.
    (The clean selection is internal to the methods - templates, noise spectra, correction fits - and is
    deliberately not used for the reported spectrum.)"""
    res = {}
    for col in ["amplitude", "amplitude_drift", "amplitude_temp"]:
        if col in cols:
            res[col] = {"all": fwhm_of(np.asarray(cols[col], dtype=float))}
    return _jsonable(res)


def _pop_T_columns(stats: dict, cols: dict):
    if "_T_weight" in stats:
        cols["T_fit_weight"] = stats.pop("_T_weight")
        cols["T_valid"] = stats.pop("_T_valid")


def restats(verbose: bool = True, recorrect: bool = False):
    """Recompute the stored FWHM statistics of every finished run (after the FWHM definition changed).
    recorrect=True also redoes the drift and temperature corrections (after changing them in common.py),
    using the cached metadata (T4, T4dt, ...) of the data file; per_trace.npz is rewritten."""
    from types import SimpleNamespace
    meta_cache = {}
    for s in sorted(RESULTS_DIR.glob("*/summary.json")):
        summary = json.loads(s.read_text(encoding="utf-8"))
        pt = s.parent / "per_trace.npz"
        if summary.get("status") != "done" or not pt.exists():
            continue
        with np.load(pt) as z:
            cols = {k: z[k] for k in z.files}
        if "amplitude" not in cols:
            continue
        clean = cols.get("clean", np.ones(len(cols["amplitude"]), bool)).astype(bool)
        st = summary.setdefault("stats", {})
        if recorrect and summary.get("data_file"):
            from .data import PROJECT_DIR, cache_dir_for
            f = summary["data_file"]
            if f not in meta_cache:
                meta_cache[f] = dict(np.load(cache_dir_for(PROJECT_DIR / "data" / f) / "meta.npz"))
            A = cols["amplitude"].astype(float)
            ds = SimpleNamespace(meta={k: v[:len(A)] for k, v in meta_cache[f].items()})
            cols["amplitude_drift"], s1 = drift_correct(A, clean)
            cols["amplitude_temp"], s2 = temperature_correct(ds, A, clean)
            _pop_T_columns(s2, cols)
            st.pop("temperature_fit", None)
            st.update(_jsonable({**s1, **s2}))
            np.savez(pt, **cols)
        st["fwhm_adc"] = fwhm_stats(cols, clean)
        st.pop("median_reduced_chi2_clean", None)
        if "chi2" in cols and st.get("ndf"):
            st["median_reduced_chi2"] = float(np.nanmedian(cols["chi2"]) / st["ndf"])
        st["median_amplitude"] = float(np.nanmedian(cols["amplitude"]))
        s.write_text(json.dumps(_jsonable(summary), indent=2), encoding="utf-8")
        if verbose:
            f = summary["stats"]["fwhm_adc"]
            print(f"{summary['id']:<45} FWHM (all traces) raw {f['amplitude']['all']['fwhm']:.2f}  "
                  f"temp {(f.get('amplitude_temp', {}).get('all', {}).get('fwhm') or float('nan')):.2f}")


class Run:
    def __init__(self, method: str, params: dict, ds=None, label: str | None = None, kind: str = "method"):
        stamp = _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
        slug = re.sub(r"[^A-Za-z0-9_-]+", "-", f"{method}" + (f"_{label}" if label else "")).strip("-")
        self.id = f"{stamp}_{slug}"
        self.dir = RESULTS_DIR / self.id
        (self.dir / "figures").mkdir(parents=True, exist_ok=True)
        self.ds = ds
        self.columns: dict[str, np.ndarray] = {}
        self.model: dict | None = None
        self.stats: dict = {}
        self.t_start = time.time()
        self.summary = {"id": self.id, "kind": kind, "method": method, "label": label, "params": _jsonable(params),
                        "created": _dt.datetime.now().isoformat(timespec="seconds"), "status": "running",
                        "pid": os.getpid(),
                        "data_file": str(ds.root_file.name) if ds is not None else None,
                        "N": int(ds.N) if ds is not None else None}
        self._write_summary()
        self._log = open(self.dir / "log.txt", "a", encoding="utf-8")

    # ---------------------------------------------------------------- recording
    def log(self, *msg):
        text = " ".join(str(m) for m in msg)
        try:
            print(text, flush=True)
        except UnicodeEncodeError:  # Windows console code page; the log file keeps the full text
            print(text.encode("ascii", "replace").decode(), flush=True)
        self._log.write(text + "\n")
        self._log.flush()

    def set_columns(self, **cols):
        for k, v in cols.items():
            self.columns[k] = np.asarray(v)

    def set_flags(self, flags: dict):
        for name, mask in flags.items():
            self.columns[f"flag:{name}"] = np.asarray(mask, dtype=bool)

    def set_model(self, kind: str, **arrays):
        self.model = {"kind": kind, **arrays}

    def add_stats(self, **stats):
        self.stats.update(_jsonable(stats))

    def add_figure(self, name: str, fig: dict):
        safe = re.sub(r"[^A-Za-z0-9_-]+", "_", name)
        order = len(list((self.dir / "figures").glob("*.json")))
        (self.dir / "figures" / f"{order:02d}_{safe}.json").write_text(json.dumps(_jsonable(fig)), encoding="utf-8")

    def write_notes(self, text: str):
        (self.dir / "notes.md").write_text(text, encoding="utf-8")

    # ---------------------------------------------------------------- finishing
    def finalize(self):
        """Adds drift- and temperature-corrected amplitudes + summary statistics, then writes everything."""
        cols = self.columns
        if "amplitude" in cols and self.ds is not None:
            A = cols["amplitude"].astype(float)
            clean = cols.get("clean", np.ones(len(A), dtype=bool)).astype(bool)
            cols["clean"] = clean
            cols.setdefault("event", np.arange(len(A)))
            cols.setdefault("noise_sigma", self.ds.noise_sigma)
            cols.setdefault("baseline", self.ds.baselines)
            cols.setdefault("baseline_slope", self.ds.baseline_slope)
            cols.setdefault("T4", self.ds.meta["T4"].astype(float))
            try:
                cols["amplitude_drift"], s1 = drift_correct(A, clean)
                cols["amplitude_temp"], s2 = temperature_correct(self.ds, A, clean)
                _pop_T_columns(s2, cols)
                self.stats.update(_jsonable({**s1, **s2}))
            except Exception as e:  # noqa: BLE001
                self.log(f"[finalize] corrections failed: {e}")
            self.stats["fwhm_adc"] = fwhm_stats(cols, clean)
            self.stats["n_clean"] = int(clean.sum())  # internal (template selection), not shown as a split
            self.stats["median_amplitude"] = float(np.nanmedian(A))
            if "chi2" in cols and "ndf" in self.stats:
                self.stats["median_reduced_chi2"] = float(np.nanmedian(cols["chi2"]) / self.stats["ndf"])
        if cols:
            np.savez(self.dir / "per_trace.npz", **cols)
        if self.model is not None:
            np.savez(self.dir / "model.npz", **self.model)
        self.summary.update(status="done", runtime_s=round(time.time() - self.t_start, 1), stats=self.stats)
        self._write_summary()
        self._log.close()
        self.log = print  # type: ignore[assignment]
        print(f"\nRun saved: results/{self.id}")
        return self

    def fail(self, err: BaseException):
        import traceback
        self.log(traceback.format_exc())
        self.summary.update(status="failed", error=str(err), runtime_s=round(time.time() - self.t_start, 1))
        self._write_summary()

    def _write_summary(self):
        (self.dir / "summary.json").write_text(json.dumps(_jsonable(self.summary), indent=2), encoding="utf-8")
