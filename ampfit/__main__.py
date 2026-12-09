"""Command line:

    python -m ampfit run <method> [--set key=value ...] [--label text] [--n-max N] [--data file.root]
    python -m ampfit list                       # methods with their default parameters
    python -m ampfit runs                       # finished runs with their FWHM
    python -m ampfit serve [--port 8765]        # start the dashboard
"""
import argparse
import ast
import json
import sys

from . import methods


def _parse_sets(items):
    out = {}
    for it in items or []:
        k, _, v = it.partition("=")
        try:
            out[k] = ast.literal_eval(v)
        except (ValueError, SyntaxError):
            out[k] = v
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(prog="ampfit")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("method")
    r.add_argument("--set", nargs="*", default=[], help="parameter overrides key=value")
    r.add_argument("--label", default=None)
    r.add_argument("--n-max", type=int, default=None, help="only the first N traces (quick test)")
    r.add_argument("--data", default=None)
    sub.add_parser("list")
    sub.add_parser("runs")
    rs = sub.add_parser("restats", help="recompute stored FWHM statistics of all finished runs")
    rs.add_argument("--recorrect", action="store_true", help="also redo the drift/temperature corrections")
    s = sub.add_parser("serve")
    s.add_argument("--port", type=int, default=8765)
    a = ap.parse_args(argv)

    if a.cmd == "list":
        for name in methods.METHODS:
            m = methods.get(name)
            print(f"{name}: {json.dumps(m.PARAMS)}\n    {m.DESCRIPTION}\n")
        return
    if a.cmd == "runs":
        from .results import RESULTS_DIR
        for d in sorted(RESULTS_DIR.glob("*/summary.json")):
            s = json.loads(d.read_text())
            f = (s.get("stats") or {}).get("fwhm_adc", {})
            fw = lambda col: (f.get(col, {}).get("all", {}) or {}).get("fwhm")  # noqa: E731
            fmt = lambda x: f"{x:.2f}" if isinstance(x, (int, float)) else "-"  # noqa: E731
            print(f"{s['id']:<55} {s['status']:<8} FWHM: raw {fmt(fw('amplitude'))}  "
                  f"drift {fmt(fw('amplitude_drift'))}  temp {fmt(fw('amplitude_temp'))} ADC")
        return
    if a.cmd == "restats":
        from .results import restats
        restats(recorrect=a.recorrect)
        return
    if a.cmd == "serve":
        from dashboard.server import serve
        serve(a.port)
        return

    from .data import load_dataset
    from .results import Run
    mod = methods.get(a.method)
    params = {**mod.PARAMS, **_parse_sets(a.set)}
    unknown = set(params) - set(mod.PARAMS)
    if unknown:
        sys.exit(f"Unknown parameter(s) for {a.method}: {', '.join(unknown)}. Known: {', '.join(mod.PARAMS)}")
    ds = load_dataset(a.data, n_max=a.n_max)
    run = Run(a.method, {**params, "n_max": a.n_max}, ds, label=a.label)
    run.summary["description"] = mod.DESCRIPTION
    run.log(f"Run {run.id}: {a.method} on {ds.N} traces, params {params}")
    try:
        mod.run(ds, run, **params)
        run.finalize()
    except BaseException as e:
        run.fail(e)
        raise


if __name__ == "__main__":
    main()
