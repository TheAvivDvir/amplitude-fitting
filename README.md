# amplitude-fitting

Pulse-amplitude extraction for a **metallic magnetic calorimeter (MMC)** pixel, with a browser dashboard to run,
inspect and compare the methods. The goal is the best energy resolution (smallest FWHM) of the **122 keV line**.

Several amplitude methods are implemented side by side, from a simple pulse-height estimate to an optimal filter, so
they can be compared on the same data and with the same corrections:

| method | idea |
|---|---|
| `fleischmann` | Optimal filter (A. Fleischmann's dissertation): a template fit in the frequency domain, weighted by the measured noise spectrum; template and noise rebuilt iteratively from clean traces |
| `katherina` | Template fit A·T + c with a time shift, χ² cut, temperature and gain-drift correction, as described in K. von Schoeler's PhD thesis |
| `zscore_minuit` | Analytic pulse-shape formula fitted to every trace with MINUIT |
| `exponent_fit`, `exponent_fit_2` | Double-exponential pulse-shape fits |
| `baseline` | Highest sample above the baseline (reference) |

Every method ends with the same steps: a drift correction, a temperature correction (amplitude vs. the temperature
reading T4) and a Gaussian fit of the line (FWHM = 2.355 σ, bin-integrated, energy calibrated to 122 keV).
`fleischmann` and `katherina` additionally apply the thesis' **gain-drift correction** (piecewise in time).

## Results so far (pixel 11, 122 keV line)

| | temperature-corrected | temperature + gain drift |
|---|---|---|
| `fleischmann` (optimal filter) | 42.2 eV | 35.0 eV (≈ 37.5 eV in a cross-check) |
| `katherina` (thesis corrections) | 52.8 eV | 38.2 eV (≈ 39.4 eV in a cross-check) |

With the same corrections applied to both, the optimal filter's amplitudes are 2–5 eV better. The cross-check
estimates the gain drift from half of the events and measures the line on the other half, because only one line is
available here (the thesis corrects on one line and measures on another). The per-method **Algorithm** pages in
the dashboard explain each step with the numbers of the runs.

## Data

Not included in the repository. The code expects a ROOT file in `data/` (default
`data/rawdata_with_temperature_pixel11_01_10_26.root`, or `--data <file>`) with an RNTuple `RawPulseData`: one row per
pulse with `RawTrace` (16384 samples, trigger at sample 4094), `T4` / `T4_uncertainty` / `T4dt` (temperature reading,
its uncertainty and age) and `Timestamp`. Traces are cached outside the project folder on first load
(`%LOCALAPPDATA%/ampfit_cache`, or the `AMPFIT_CACHE` environment variable).

## Installation

Python 3.10+ with

```
pip install numpy scipy uproot awkward iminuit
```

The dashboard uses only the Python standard library on the server side and Plotly.js / KaTeX in the browser.

## Usage

```
python -m ampfit serve                                     # dashboard at http://localhost:8765
python -m ampfit list                                      # methods and their default parameters
python -m ampfit run fleischmann                           # full run (about 1 minute)
python -m ampfit run fleischmann --set z_cut=4 --label z4  # parameter override, label shown in the dashboard
python -m ampfit run katherina --n-max 500 --label test    # quick test on the first 500 traces
python -m ampfit runs                                      # finished runs with their FWHM
python -m ampfit restats --recorrect                       # recompute corrections and FWHM of all runs
```

On Windows, `start_dashboard.bat` starts the server and opens the browser. Runs can also be started, stopped and
deleted from the dashboard. Each run is written to `results/<run_id>/` (not in the repository).

### Dashboard tabs

- **Spectrum**: amplitude or energy spectrum with the Gaussian line fit (raw / drift- / temperature-corrected /
  T + gain drift).
- **Traces**: any single trace with its fit and residual.
- **Diagnostics**: χ² vs. amplitude, amplitude vs. event and trigger time, the temperature fit and its residuals,
  baseline noise.
- **Compare**: several runs side by side.
- **Method plots**: plots specific to a method (template, noise spectrum, optimal filter, correction scans).
- **Algorithm**: a step-by-step explanation of the method, with formulas and the run's numbers.
- **Notes & log**: interpretation notes and the run log.

## Layout

```
ampfit/data.py        loading the ROOT file, trace cache, baselines, noise, baseline slope
ampfit/common.py      robust statistics, clean-trace flags, drift and temperature correction, FWHM fit
ampfit/thesis.py      temperature and gain-drift correction as in K. von Schoeler's thesis
ampfit/models.py      pulse-shape models, fit reconstruction for the Traces tab
ampfit/results.py     Run: writes results/<run_id>/ (summary, per-trace columns, model, figures, log, notes)
ampfit/figures.py     helpers for Plotly figure dicts
ampfit/methods/       one module per method (DESCRIPTION, PARAMS, run()); algorithms/*.md = Algorithm pages
analyses/             studies across runs (e.g. the resolution floor)
dashboard/            standard-library HTTP server + static Plotly front end
*.ipynb               the original notebook implementations the methods were ported from
```

## References

- A. Fleischmann, PhD dissertation (optimal filter: ch. 5.2.2, 7.3.2).
- K. von Schoeler, PhD thesis (template fits, χ² cut, temperature and gain-drift correction: ch. 3.2–3.5, app. A.6).
- H. Hadenfeldt, master thesis.
