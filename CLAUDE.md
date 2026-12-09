# amplitude_fitting — working agreement

The user works **through the dashboard, not the code**. They look at plots and describe what they want;
Claude does all coding, runs the analysis, and makes the result visible in the dashboard. Answers should
point to what to look at in the dashboard (tab, run, trace number), not to code.

## Physics / data

- `data/rawdata_with_temperature_pixel11_01_10_26.root`: RNTuple `RawPulseData`, 9665 pulses of pixel 11
  (metallic magnetic calorimeter), 16384 samples each, trigger (`PretriggerDelay`) at sample 4094.
  Fields: RawTrace, T4 (temperature reading), T4_uncertainty, T4dt (age of the reading), Timestamp, ...
- Baseline region = first 80% of the pre-trigger region (samples 0..3274): the pulse starts rising before the trigger.
- Goal: best energy resolution = smallest FWHM of the amplitude spectrum (main line).
- **The main line is at 122 keV.** Energy calibration: one point through zero, E = amplitude × 122 keV / (fitted
  line position in ADC) — done per run and per amplitude column (`common.LINE_ENERGY_KEV`, `LINE_KEV` in app.js).
  Stored stats have `fwhm_eV` / `ev_per_adc`; the sidebar shows FWHM in eV; Spectrum and Compare have an
  "Energy (keV)" mode (bin width then in eV). ~9.4 eV per ADC count. Quote resolutions in eV at 122 keV.
- References in the folder: Fleischmann dissertation (optimal filter, ch. 5.2.2 / 7.3.2), von Schoeler PhD thesis,
  Hadenfeldt master thesis.
- The `*.ipynb` notebooks are the original implementations; `ampfit/methods/` are faithful ports of them.
  The notebooks are kept for reference, new work goes into `ampfit/`.

## Layout

```
ampfit/data.py        load_dataset(): trace cache (outside Dropbox, %LOCALAPPDATA%/ampfit_cache), baselines, noise, slope
ampfit/common.py      robust_z, histogram_fwhm, shift_rows, standard clean-selection flags, drift/temperature correction
ampfit/models.py      pulse-shape models + reconstruct_fit() (how the dashboard redraws a run's fit for one trace)
ampfit/results.py     Run: writes results/<run_id>/ (summary.json, per_trace.npz, model.npz, figures/*.json, log.txt, notes.md)
ampfit/figures.py     helpers for Plotly figure dicts -> run.add_figure(name, fig)
ampfit/methods/*.py   one module per method: DESCRIPTION, PARAMS, run(ds, run, **params); registered in methods/__init__.py
dashboard/            stdlib HTTP server + static Plotly front end (reads results/ only)
results/              one folder per run — this is what the dashboard shows
```

## Commands

```
python -m ampfit serve                                   # dashboard at http://localhost:8765 (auto-refreshes every 3 s)
python -m ampfit list                                    # methods and their default parameters
python -m ampfit run fleischmann                         # full run (~1 min)
python -m ampfit run fleischmann --set z_cut=4 --label z4   # parameter override + label shown in the dashboard
python -m ampfit run katherina --n-max 500 --label test  # quick test on the first 500 traces
python -m ampfit runs                                    # list runs with FWHM (raw / drift / temperature-corrected)
python -m ampfit restats --recorrect                     # redo drift/temperature corrections + FWHM of all runs
```

The user can also start runs from the dashboard ("▶ New run" in the top bar, or "↻ Rerun with changes…" on a run):
`POST /api/run` launches the same `python -m ampfit run ...` as a separate process; parameters come from each method's
`PARAMS` (values are coerced to the default's type), so **a new parameter or method appears in that form
automatically** once it is in `PARAMS` / `methods.METHODS`. Running runs can be stopped from the page
(`POST /api/run/<id>/stop`, uses the `pid` in summary.json; status becomes "stopped"). Launch errors land in
`results/_launch/`. Runs can be deleted from the page ("🗑 Delete run"): the folder is moved to `results/_trash/`
(not permanently deleted; restore by moving it back).

Runtimes on all 9665 traces: baseline, katherina, exponent_fit_2, fleischmann ~10 s–2 min.
exponent_fit (free curve_fit per trace) and zscore_minuit (free MINUIT per trace) take tens of minutes or more —
run them in the background and tell the user they will appear in the dashboard when done
(a "running" badge shows meanwhile, and the Notes & log tab streams the log).

## How to do things

- **Change a method / try an idea**: edit or add a module in `ampfit/methods/`, run it with a `--label` that says
  what changed, then tell the user which run to open and which tab to compare in. Don't overwrite or delete old runs
  (they are the history); ask before deleting any `results/` folder.
- **Algorithm tab**: every method has `ampfit/methods/algorithms/<method>.md` (Markdown + LaTeX in `$...$` / `$$...$$`,
  rendered with KaTeX), followed on the page by the shared steps in `_common.md`. Keep them in sync with the code when
  a method or a shared step (clean flags, corrections, FWHM fit) changes; a new method needs its own page.
  A page starting with `<!-- standalone` gets no `_common.md` appended. `fleischmann.md` (2026-12-09, user's request) is
  being rewritten as a chronological walk through `run()`: one step at a time, helpers explained in `<details>`
  fold-out boxes, simple words. User feedback: focus on concepts and math, not code (code only as a small grey
  "In the code:" line per step), real numbers from the run; write one step, then ask before the next. Every `## Step ...` section is folded into a `<details class="step">`
  by `foldSteps` in app.js (user's request). Complete (steps 1–7, 2026-12-09). It quotes numbers of run
  20261209-124214_fleischmann (detrend default) and explains the shared steps itself (step 3 clean flags, step 7 corrections + FWHM),
  so a change to those in common.py must also be made there, not only in `_common.md`. `katherina.md` (4 steps) and
  `zscore_minuit.md` (6 steps) were rewritten the same way on 2026-12-09; the other methods still use the old style.
- **New method**: copy the structure of an existing module. Must set columns `amplitude` (ADC counts, peak above
  baseline) and `clean` (bool). Should set `chi2` + `run.add_stats(ndf=...)`, flags (`run.set_flags`) and a fit model
  (`run.set_model("template", template=...)` with columns A, c, shift, or `"function"` with `p:<name>` columns and
  the function in `models.FUNCTIONS`) so the Traces tab can draw the fit. `finalize()` adds drift- and
  temperature-corrected amplitudes and FWHM stats automatically.
- **Extra plots** for a run: `run.add_figure(name, figure([...]))` — they appear in "Method plots".
  Use `ampfit.figures` helpers or any Plotly.js figure dict. Prefer adding a plot to the dashboard over printing numbers.
- **Interpretation**: after a run the user cares about, write `results/<run_id>/notes.md` (Markdown) with what the
  run shows, numbers, and what to look at — it appears in the "Notes & log" tab. Keep conversational answers short
  and put the durable analysis there.
- **Ad-hoc analysis across runs** (e.g. a study scanning a parameter): write a script that creates a
  `Run("analysis-name", params, ds, kind="analysis")`, adds figures (+ optional notes), and calls `finalize()`.
  It shows up as its own entry in the run list. Put such scripts in `analyses/`.
- **Dashboard changes** (new tab, new plot type): `dashboard/static/app.js` + `index.html` + `style.css`;
  the server API is in `dashboard/server.py`. Reload the browser after editing static files; restart the server
  after editing `server.py` or anything in `ampfit/models.py`.
- **Always report and plot ALL traces** (user's choice, 2026-11-30). The clean/flagged selection is internal to the
  methods (building templates, noise spectra, fitting the drift/temperature corrections) and is never shown as a split
  in the dashboard or used for the reported FWHM. Methods still store `clean` and `flag:*` columns for that internal use.
- Every run stores `time_s` (trigger time, s, from Timestamp in ns; added by `finalize`, backfilled by `restats`).
  Diagnostics tab: "Temperature-corrected amplitude vs. trigger time" (clean traces, median per minute; user's request).
- Units: everything stored in ADC counts. The dashboard can show amplitudes relative to the median.
- FWHM (user's choice, 2026-11-30): **Gaussian fit** to the histogram peak, FWHM = 2.3548 σ
  (`common.gaussian_fit_fwhm`; dashboard: `gaussFit` in app.js — keep the two identical). **Bin-integrated** (user's
  choice, 2026-11-30): expected counts = Gaussian integrated over each bin, so the FWHM does not depend on the bin width
  (centre-sampled fits widened the line by up to ~15% at 4-ADC bins). Bin width: Shimazaki–Shinomoto optimum over
  0.25–8 ADC (`common.optimal_bin_width` / `optimalBinAdc`, dashboard "auto" box; minimum fit χ²/ndf was tried and
  always picks the narrowest bin, so it is not used). Poisson weights, fit window μ ± 2.5σ re-centred 3 times (adjustable in the Spectrum tab). The old
  read-off-the-histogram value is still stored as `fwhm_histogram` for reference. After changing the FWHM definition,
  run `python -m ampfit restats` so the stored values of all runs are recomputed.

## Findings so far (keep updated)
- Temperature correction uses a robust (Tukey biweight) linear fit A = a + b (T4 - T_ref) since 2026-11-30
  (`common.temperature_correct`; was plain least squares, which outliers pulled off the trend). Stats: T_fit_method,
  n_T_zero_weight, T_resid_robust_sigma_adc; columns T_fit_weight / T_valid; Diagnostics tab shows fit + residuals.
- Temperature-corrected FWHM at 122 keV (robust T fit, bin-integrated Gaussian, auto bin): exponent_fit_2 44.5 eV,
  exponent_fit 45.5, fleischmann (pretrigger noise) 45.6, zscore_minuit 45.7, katherina 46.2, baseline 89.8.
- T_ref of the temperature correction = median T4 of all valid readings, the same for every run (2026-11-30; was each
  run's own fit-set mean, which shifted T-corrected line centres by up to ~8 ADC between methods). Line centres
  (Compare tab column) then differ only by the amplitude definition: exponent_fit_2 / zscore_minuit / katherina agree
  within 0.6 ADC; fleischmann -2.3 (template scaled to the average pulse's highest sample); baseline +11 (max sample,
  noise bias); exponent_fit -26 (free double-exponential peak sits low). Each run is energy-calibrated to its own centre.
- The optimal filter (fleischmann) was worse (65-70 eV) only because of its noise model: the notebook takes the noise
  spectrum from clean-trace residuals, which contain T-dependent pulse-shape variation (up to 6x the real noise below
  k~30). Since 2026-11-30 the default is `noise_source="pretrigger"` (pulse-free samples 0..3274, Welch/Hann,
  power-law extrapolation below k=5): 45.9 eV, tied with the best; noise limit 15.5 eV.
- Every method stops at ~46 eV, 3x the noise limit. Not slow drift, not baseline level, pulse-shape PCs give ~1 eV.
  T4 and the amplitude agree on fast (event-to-event) T changes (r~0.8) but differ by sigma~274 T4 units (noise: 88);
  roughly half T4 reading error, half non-noise amplitude scatter. See the "resolution-floor" analysis run and
  `analyses/resolution_floor.py`.
- fleischmann's shift is stuck at 0 (2026-12-09): the DFT wraps the trace, whose end (pulse still at 29%) does not
  match its start, so the filtered trace has a 63-ADC spike at lag 0. Real jitter (katherina / zscore_minuit) is
  ~±0.66 samples. Missing time fit costs <0.014 ADC; but removing the edge jump (subtract a start-to-end line from
  trace and template) changes amplitudes by ~0.7 ADC rms. Tested 2026-12-09: param `edge="detrend"` (line through
  mean of first/last 32 samples, `remove_edge_jump`) -> T-corrected 42.2 eV vs 45.6 (bootstrap 3.0 ± 1.2 eV), shifts
  real (r=0.98 with zscore_minuit). Run 20261209-122059 (now in _trash; same numbers as 20261209-124214). **Default is now "detrend"**
  (user's choice, 2026-12-09); the Algorithm page describes it (step 2a) with that run's numbers.
- fleischmann gain drift (2026-12-09, user's request): param `gain_drift="thesis"` (default) applies the thesis ch. 3.5
  gain-drift correction after the shared temperature correction, in `Run.finalize` (stats `gain_drift`; restats
  --recorrect redoes it) -> column amplitude_final ("T + gain drift"). Run 20261209-133046: 42.2 -> 35.0 eV; scan has no
  minimum, so the shortest interval (30 s) is used. Even/odd cross-check: 41.6 -> 37.5 eV (stored value ~2 eV
  optimistic); katherina same check 53.1 -> 39.4.
- katherina (2026-12-09, user's goal: **as close as possible to K. von Schoeler's thesis**, to compare with fleischmann;
  skip what partial data cannot support, don't force it). Follows thesis ch. 3.2 (detector-wide noise `noise_ref="pixel"`,
  fractional shift `frac_step`, clean = chi2-cut G<=2), ch. 3.4 temperature and ch. 3.5/A.6 gain drift
  (`corrections="thesis"`, `ampfit/thesis.py`): co-triggered T4 only (T4dt<1 ms; real readings exist only for t<2816 s),
  hold-off vs earlier events of this pixel (scanned -> 0.1 s), natural spline over time, plain LS on line events,
  A/(c0+c1 T); then piecewise-in-time gain drift, interval from the R=a2/dt+a1 dt+a0 fit (61 s). The method writes its
  own `amplitude_temp` and `amplitude_final` (dashboard button "T + gain drift"); finalize/restats then skip the shared
  temperature correction (stats `corrections="thesis"`). Template selection stays the notebook's chi2-vs-median cut
  (stand-in for the thesis' hand-picked reference + 2 sigma). Run 20261209-131600: T 52.8 eV, T+drift 38.2 eV.
  Same corrections on both: shared T katherina 46.8 / fleischmann 42.2; thesis T+drift 38.2 / 36.5 eV. Gain drift is
  partly optimistic (same line corrects and measures; even/odd cross-check ~41-42 eV). The old notebook version had
  4 traces with a pre-trigger pulse in the template (fixed by the pixel noise).
- zscore_minuit (2026-12-09): chi2/ndf 5.6 comes almost entirely from the rise (samples 3800-4600, residual ~80x noise^2,
  ~±60 ADC): the 8-parameter formula does not follow the pulse start.
- Temperature correction only covers the 2813 traces with a fresh T4 reading; compare methods on those traces.
