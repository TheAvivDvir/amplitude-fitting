"""Dataset loading.

The ROOT file (RNTuple "RawPulseData") is converted once into a numpy cache outside Dropbox
(default: %LOCALAPPDATA%/ampfit_cache, override with the AMPFIT_CACHE environment variable).
After that every method and the dashboard read the traces from the cache (fast, memory-mapped).
"""
from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

PROJECT_DIR = Path(__file__).resolve().parent.parent
DEFAULT_DATA = PROJECT_DIR / "data" / "rawdata_with_temperature_pixel11_01_10_26.root"
META_FIELDS = ["PixelNo", "PretriggerDelay", "PrevTimestamp", "T4", "T4_uncertainty", "T4dt", "Timestamp"]


def cache_root() -> Path:
    base = os.environ.get("AMPFIT_CACHE") or os.path.join(
        os.environ.get("LOCALAPPDATA", str(Path.home())), "ampfit_cache")
    return Path(base)


def cache_dir_for(root_file: Path) -> Path:
    st = root_file.stat()
    return cache_root() / f"{root_file.stem}_{st.st_size}_{int(st.st_mtime)}"


def build_cache(root_file: Path, chunk: int = 500, verbose: bool = True) -> Path:
    """Convert the ROOT file into traces.npy (smallest integer dtype that fits) + meta.npz."""
    import uproot
    import awkward as ak

    out = cache_dir_for(root_file)
    if (out / "done").exists():
        return out
    out.mkdir(parents=True, exist_ok=True)
    nt = uproot.open(root_file)["RawPulseData"]
    N = nt.num_entries
    first = ak.to_numpy(nt.arrays(["RawTrace"], entry_stop=1)["RawTrace"])
    n_samples = first.shape[1]
    tmp = np.lib.format.open_memmap(out / "traces_int32.npy", mode="w+", dtype=np.int32, shape=(N, n_samples))
    lo, hi = np.inf, -np.inf
    for start in range(0, N, chunk):
        stop = min(start + chunk, N)
        a = ak.to_numpy(nt.arrays(["RawTrace"], entry_start=start, entry_stop=stop)["RawTrace"])
        tmp[start:stop] = a
        lo, hi = min(lo, a.min()), max(hi, a.max())
        if verbose:
            print(f"  caching traces {stop}/{N}", flush=True)
    tmp.flush()
    if np.iinfo(np.int16).min <= lo and hi <= np.iinfo(np.int16).max:
        final = np.lib.format.open_memmap(out / "traces.npy", mode="w+", dtype=np.int16, shape=(N, n_samples))
        for start in range(0, N, chunk):
            final[start:start + chunk] = tmp[start:start + chunk]
        final.flush()
        del final, tmp
        (out / "traces_int32.npy").unlink()
    else:
        del tmp
        (out / "traces_int32.npy").rename(out / "traces.npy")
    meta = nt.arrays(META_FIELDS)
    np.savez(out / "meta.npz", **{k: ak.to_numpy(meta[k]) for k in META_FIELDS})
    (out / "source.json").write_text(json.dumps({"root_file": str(root_file), "N": N, "n_samples": n_samples}))
    (out / "done").write_text("ok")
    return out


@dataclass
class Dataset:
    """All traces of one file plus per-trace quantities from the pulse-free baseline region.

    traces          float64 (N, n_samples), ADC counts (call .load_traces() / use .traces)
    raw             memory-mapped integer traces (cheap; used by the dashboard)
    trigger_sample  PretriggerDelay (min over events)
    baseline_end    samples [0, baseline_end) are the baseline region (first 80% of the pre-trigger region)
    baselines, noise_sigma, baseline_slope  per trace, ADC counts (slope: ADC counts per sample)
    meta            dict of the scalar ROOT fields (T4, T4_uncertainty, T4dt, Timestamp, ...)
    """
    root_file: Path
    raw: np.ndarray
    meta: dict
    trigger_sample: int
    baseline_end: int
    baselines: np.ndarray
    noise_sigma: np.ndarray
    baseline_slope: np.ndarray
    _traces: np.ndarray | None = field(default=None, repr=False)

    @property
    def N(self) -> int:
        return self.raw.shape[0]

    @property
    def n_samples(self) -> int:
        return self.raw.shape[1]

    @property
    def t(self) -> np.ndarray:
        return np.arange(self.n_samples, dtype=np.float64)

    @property
    def traces(self) -> np.ndarray:
        if self._traces is None:
            self._traces = np.asarray(self.raw, dtype=np.float64)
        return self._traces

    def trace(self, i: int) -> np.ndarray:
        return np.asarray(self.raw[i], dtype=np.float64)


def load_dataset(root_file: str | Path | None = None, n_max: int | None = None,
                 baseline_fraction: float = 0.8) -> Dataset:
    root_file = Path(root_file) if root_file else DEFAULT_DATA
    cdir = build_cache(root_file)
    raw = np.load(cdir / "traces.npy", mmap_mode="r")
    meta = dict(np.load(cdir / "meta.npz"))
    if n_max is not None:
        raw = raw[:n_max]
        meta = {k: v[:n_max] for k, v in meta.items()}
    trigger_sample = int(meta["PretriggerDelay"].min())
    baseline_end = int(trigger_sample * baseline_fraction)

    stats_file = cdir / f"baseline_stats_{baseline_end}.npz"
    if stats_file.exists():
        s = np.load(stats_file)
        baselines, noise_sigma, slope = s["baselines"], s["noise_sigma"], s["baseline_slope"]
    else:
        full = np.load(cdir / "traces.npy", mmap_mode="r")
        tb = np.arange(baseline_end, dtype=np.float64)
        tb -= tb.mean()
        b, ns, sl = [], [], []
        for start in range(0, full.shape[0], 1000):
            x = np.asarray(full[start:start + 1000, :baseline_end], dtype=np.float64)
            b.append(x.mean(axis=1))
            ns.append(x.std(axis=1))
            sl.append(x @ tb / (tb @ tb))
        baselines, noise_sigma, slope = map(np.concatenate, (b, ns, sl))
        np.savez(stats_file, baselines=baselines, noise_sigma=noise_sigma, baseline_slope=slope)
    if n_max is not None:
        baselines, noise_sigma, slope = baselines[:n_max], noise_sigma[:n_max], slope[:n_max]
    return Dataset(root_file, raw, meta, trigger_sample, baseline_end, baselines, noise_sigma, slope)
