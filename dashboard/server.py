"""Local dashboard server (standard library only). Start with:  python -m ampfit serve   -> http://localhost:8765

It only reads: results/ (written by `python -m ampfit run ...`) and the trace cache. New runs appear automatically.
"""
from __future__ import annotations

import ast
import json
import re
import math
import os
import shutil
import signal
import subprocess
import sys
import threading
import time
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import numpy as np

from ampfit.data import PROJECT_DIR, load_dataset
from ampfit.models import reconstruct_fit
from ampfit.results import RESULTS_DIR

STATIC = Path(__file__).resolve().parent / "static"
_lock = threading.Lock()
_ds = None
_cache: dict = {}
_children: list = []  # processes started from the dashboard (kept so they are not garbage-collected)


def dataset():
    global _ds
    with _lock:
        if _ds is None:
            _ds = load_dataset()
        return _ds


def _clean(x):
    """JSON-safe: NaN/inf -> None, numpy -> python."""
    if isinstance(x, dict):
        return {k: _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, np.ndarray):
        if x.dtype.kind == "f":
            return [None if not math.isfinite(v) else round(v, 6) for v in x.tolist()]
        return x.tolist()
    if isinstance(x, (float, np.floating)):
        return None if not math.isfinite(x) else float(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def _load_npz(path: Path):
    key = str(path)
    mtime = path.stat().st_mtime
    hit = _cache.get(key)
    if hit and hit[0] == mtime:
        return hit[1]
    with np.load(path, allow_pickle=False) as z:
        data = {k: z[k] for k in z.files}
    _cache[key] = (mtime, data)
    return data


ALGO_DIR = Path(__file__).resolve().parent.parent / "ampfit" / "methods" / "algorithms"


def algorithm_text(method: str) -> str:
    """Markdown (with LaTeX) explaining a method: algorithms/<method>.md followed by the shared steps (_common.md)."""
    if not re.fullmatch(r"[A-Za-z0-9_-]+", method):
        return ""
    f = ALGO_DIR / f"{method}.md"
    common = ALGO_DIR / "_common.md"
    if not f.exists():
        return ""
    text = f.read_text(encoding="utf-8")
    if "<!-- standalone" in text:  # page explains the shared steps itself
        return text
    return text + ("\n\n---\n\n" + common.read_text(encoding="utf-8") if common.exists() else "")


def list_runs():
    out = []
    for s in RESULTS_DIR.glob("*/summary.json"):
        try:
            d = json.loads(s.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            continue
        rd = s.parent
        d["has_notes"] = (rd / "notes.md").exists()
        d["n_figures"] = len(list((rd / "figures").glob("*.json"))) if (rd / "figures").exists() else 0
        d["mtime"] = max(s.stat().st_mtime, (rd / "notes.md").stat().st_mtime if d["has_notes"] else 0)
        out.append(d)
    out.sort(key=lambda d: d["id"], reverse=True)
    return out


def run_data(run_id: str):
    rd = RESULTS_DIR / run_id
    summary = json.loads((rd / "summary.json").read_text(encoding="utf-8"))
    cols = {}
    if (rd / "per_trace.npz").exists():
        cols = _load_npz(rd / "per_trace.npz")
    return {"summary": summary, "columns": {k: v for k, v in cols.items() if not k.startswith("p:")}}


def run_figures(run_id: str):
    figs = []
    for f in sorted((RESULTS_DIR / run_id / "figures").glob("*.json")):
        figs.append({"name": f.stem, "figure": json.loads(f.read_text(encoding="utf-8"))})
    return figs


def trace_payload(i: int, run_ids: list[str]):
    ds = dataset()
    y = ds.trace(i)
    out = {"index": i, "N": ds.N, "y": y, "trigger_sample": ds.trigger_sample, "baseline_end": ds.baseline_end,
           "T4": float(ds.meta["T4"][i]), "baseline": float(ds.baselines[i]), "noise_sigma": float(ds.noise_sigma[i]),
           "fits": {}}
    for rid in run_ids:
        rd = RESULTS_DIR / rid
        if not (rd / "model.npz").exists() or not (rd / "per_trace.npz").exists():
            continue
        cols = _load_npz(rd / "per_trace.npz")
        if i >= len(next(iter(cols.values()))):
            continue
        row = {k: (v[i].item() if hasattr(v[i], "item") else v[i]) for k, v in cols.items()}
        try:
            rec = reconstruct_fit(_load_npz(rd / "model.npz"), row, ds.n_samples)
        except Exception as e:  # noqa: BLE001
            rec = {"fit": None, "markers": [], "error": str(e)}
        out["fits"][rid] = {"fit": rec["fit"], "markers": rec["markers"], "row": row, "error": rec.get("error")}
    return out


def methods_info():
    from ampfit import methods
    out = []
    for name in methods.METHODS:
        m = methods.get(name)
        out.append({"name": name, "description": m.DESCRIPTION, "params": m.PARAMS})
    return out


def _coerce(value, default):
    """Form value -> the type of the default parameter."""
    if not isinstance(value, str):
        v = value
    else:
        try:
            v = ast.literal_eval(value.strip())
        except (ValueError, SyntaxError):
            v = value.strip()
    if isinstance(default, bool):
        if isinstance(v, str):
            v = v.lower() in ("true", "1", "yes")
        return bool(v)
    if isinstance(default, int) and not isinstance(v, bool) and isinstance(v, (int, float)) and float(v).is_integer():
        return int(v)
    if isinstance(default, float) and isinstance(v, (int, float)):
        return float(v)
    if isinstance(default, str):
        return str(v)
    if type(v) is not type(default) and default is not None:
        raise ValueError(f"expected {type(default).__name__}, got {v!r}")
    return v


def start_run(body: dict):
    """Launch `python -m ampfit run ...` as a separate process; it writes its own results folder."""
    from ampfit import methods
    name = body.get("method")
    if name not in methods.METHODS:
        raise ValueError(f"unknown method {name!r}")
    defaults = methods.get(name).PARAMS
    args = [sys.executable, "-m", "ampfit", "run", name]
    sets = []
    for k, v in (body.get("params") or {}).items():
        if k not in defaults:
            raise ValueError(f"unknown parameter {k!r} for {name}")
        try:
            val = _coerce(v, defaults[k])
        except ValueError as e:
            raise ValueError(f"{k}: {e}") from None
        if val != defaults[k]:
            sets.append(f"{k}={val!r}")
    if sets:
        args += ["--set", *sets]
    label = str(body.get("label") or "").strip()
    if label:
        args += ["--label", label]
    n_max = body.get("n_max")
    if n_max not in (None, "", 0, "0"):
        args += ["--n-max", str(int(n_max))]
    launch_dir = RESULTS_DIR / "_launch"
    launch_dir.mkdir(parents=True, exist_ok=True)
    err_path = launch_dir / f"{int(time.time() * 1000)}_{name}.txt"
    flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
    with open(err_path, "w", encoding="utf-8") as err:
        p = subprocess.Popen(args, cwd=str(PROJECT_DIR), stdout=subprocess.DEVNULL, stderr=err, creationflags=flags)
    _children.append(p)
    try:  # report immediate failures (bad parameters, import errors) back to the page
        code = p.wait(timeout=2.0)
        if code != 0:
            raise RuntimeError(err_path.read_text(encoding="utf-8", errors="replace").strip()[-1500:] or f"exit code {code}")
    except subprocess.TimeoutExpired:
        pass
    return {"pid": p.pid, "command": " ".join(args[1:])}


def stop_run(run_id: str):
    f = RESULTS_DIR / run_id / "summary.json"
    s = json.loads(f.read_text(encoding="utf-8"))
    if s.get("status") != "running":
        raise ValueError("run is not running")
    pid = s.get("pid")
    if not pid:
        raise ValueError("this run was started before stopping was supported")
    try:
        os.kill(int(pid), signal.SIGTERM)
    except OSError:
        pass  # already gone
    s.update(status="stopped", error="stopped from the dashboard")
    f.write_text(json.dumps(s, indent=2), encoding="utf-8")
    return {"ok": True}


def delete_run(run_id: str):
    """Moves the run folder to results/_trash/ (recoverable by moving it back)."""
    src = RESULTS_DIR / run_id
    s = json.loads((src / "summary.json").read_text(encoding="utf-8"))
    if s.get("status") == "running":
        raise ValueError("the run is still running - stop it first")
    trash = RESULTS_DIR / "_trash"
    trash.mkdir(exist_ok=True)
    dst = trash / run_id
    if dst.exists():
        dst = trash / f"{run_id}_{int(time.time())}"
    for k in [k for k in _cache if k.startswith(str(src))]:
        del _cache[k]
    shutil.move(str(src), str(dst))
    return {"ok": True, "moved_to": str(dst.relative_to(PROJECT_DIR))}


class Handler(SimpleHTTPRequestHandler):
    def __init__(self, *a, **kw):
        super().__init__(*a, directory=str(STATIC), **kw)

    def log_message(self, fmt, *args):  # quiet
        pass

    def end_headers(self):
        # static files change while we develop the dashboard: always revalidate instead of using a stale cache
        if not self.path.startswith("/api/"):
            self.send_header("Cache-Control", "no-cache")
        super().end_headers()

    def _json(self, obj, status=200):
        body = json.dumps(_clean(obj), separators=(",", ":")).encode()
        self.send_response(status)
        self.send_header("Content-Type", "application/json")
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def _text(self, text):
        body = text.encode("utf-8")
        self.send_response(200)
        self.send_header("Content-Type", "text/plain; charset=utf-8")
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):  # noqa: N802
        u = urlparse(self.path)
        parts = [p for p in u.path.split("/") if p]
        q = parse_qs(u.query)
        try:
            if parts[:1] != ["api"]:
                return super().do_GET()
            if parts[1:] == ["runs"]:
                return self._json(list_runs())
            if parts[1:] == ["methods"]:
                return self._json(methods_info())
            if len(parts) == 3 and parts[1] == "algorithm":
                return self._text(algorithm_text(parts[2]))
            if parts[1:] == ["dataset"]:
                ds = dataset()
                return self._json({"N": ds.N, "n_samples": ds.n_samples, "file": ds.root_file.name,
                                   "trigger_sample": ds.trigger_sample, "baseline_end": ds.baseline_end})
            if len(parts) >= 3 and parts[1] == "run":
                rid = parts[2]
                if ".." in rid or not (RESULTS_DIR / rid).is_dir():
                    return self._json({"error": "unknown run"}, 404)
                sub = parts[3] if len(parts) > 3 else ""
                if sub == "":
                    return self._json(run_data(rid))
                if sub == "figures":
                    return self._json(run_figures(rid))
                if sub in ("log", "notes"):
                    f = RESULTS_DIR / rid / ("log.txt" if sub == "log" else "notes.md")
                    return self._text(f.read_text(encoding="utf-8") if f.exists() else "")
            if len(parts) == 3 and parts[1] == "trace":
                runs = [r for r in q.get("runs", [""])[0].split(",") if r and ".." not in r]
                return self._json(trace_payload(int(parts[2]), runs))
            return self._json({"error": "not found"}, 404)
        except Exception as e:  # noqa: BLE001
            return self._json({"error": f"{type(e).__name__}: {e}"}, 500)


    def do_POST(self):  # noqa: N802
        parts = [p for p in urlparse(self.path).path.split("/") if p]
        # only accept requests from the dashboard page itself (blocks other websites posting to localhost)
        origin = self.headers.get("Origin")
        if origin and urlparse(origin).hostname not in ("localhost", "127.0.0.1"):
            return self._json({"error": "forbidden origin"}, 403)
        try:
            n = int(self.headers.get("Content-Length") or 0)
            body = json.loads(self.rfile.read(n) or b"{}")
            if parts == ["api", "run"]:
                return self._json(start_run(body))
            if len(parts) == 4 and parts[:2] == ["api", "run"] and ".." not in parts[2] and not parts[2].startswith("_") \
                    and (RESULTS_DIR / parts[2] / "summary.json").exists():
                if parts[3] == "stop":
                    return self._json(stop_run(parts[2]))
                if parts[3] == "delete":
                    return self._json(delete_run(parts[2]))
            return self._json({"error": "not found"}, 404)
        except (ValueError, RuntimeError) as e:
            return self._json({"error": str(e)}, 400)
        except Exception as e:  # noqa: BLE001
            return self._json({"error": f"{type(e).__name__}: {e}"}, 500)


def serve(port: int = 8765):
    RESULTS_DIR.mkdir(exist_ok=True)
    srv = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    print(f"Dashboard: http://localhost:{port}   (Ctrl+C to stop)", flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
