"""Baseline method (baseline_method.ipynb): amplitude = max(trace after baseline window) - baseline."""
import numpy as np

from ..figures import figure, points

DESCRIPTION = ("Amplitude = maximum of the trace after the baseline window minus the baseline "
               "(mean of the first 80% of the pre-trigger region). No fit, no clean selection.")
PARAMS = {}


def run(ds, run, **p):
    traces = ds.traces
    be = ds.baseline_end
    peaks = traces[:, be:].max(axis=1)
    peak_samples = traces[:, be:].argmax(axis=1) + be
    amplitude = peaks - ds.baselines
    run.log(f"peak position: median sample {np.median(peak_samples):.0f} "
            f"(range {peak_samples.min()}..{peak_samples.max()})")
    run.log(f"amplitudes: min {amplitude.min():.1f}, median {np.median(amplitude):.1f}, max {amplitude.max():.1f}")
    run.set_columns(amplitude=amplitude, clean=np.ones(ds.N, bool), peak=peaks, peak_sample=peak_samples)
    run.set_model("baseline_peak", baseline_end=be)
    run.add_figure("peak_position", figure(
        [points(np.arange(ds.N), peak_samples, "peak sample", size=2)],
        title="Peak sample vs. event", x="Event", y="Sample index"))
