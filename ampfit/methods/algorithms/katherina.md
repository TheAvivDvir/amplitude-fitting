<!-- standalone: this page does not get the shared _common.md appended; shared steps are explained where they are used -->
# Katherina's method — how our implementation works

This page follows what our implementation does, **in the order it happens** when you start a run. Boxes marked
**▸** open a side explanation. Code names are given in small grey text only so you can find things. Numbers are from
the run **"katherina · thesis: full (cuts + T + gain drift)"** (20261209-131600), which uses the current defaults.

**Goal: as close as possible to Katherina von Schoeler's PhD thesis** (ch. 3.2 template fits and χ²-cut, ch. 3.4
temperature correction, ch. 3.5 and appendix A.6 gain-drift correction), so that it can be compared with fleischmann.
Our first version was a port of her notebook. Since 2026-12-09 it follows the thesis in:

- the $\chi^2$ divided by **one noise level for the whole detector** (step 1c);
- the time shift found in **whole samples, then refined in fractions of a sample** (step 3b);
- the **χ²-cut $G \le 2$** for the clean events (step 3d);
- the thesis' **temperature correction** (step 4) and **gain-drift correction** (step 5), instead of the corrections
  shared by the other methods.

What the thesis does but our data does not allow is listed in step 6. The notebook behaviour is still available
(parameters `noise_ref = "trace"`, `frac_step = 0`, `corrections = "shared"`).

## The steps

| # | What happens |
|---|---|
| 1 | Compare every trace with the median trace → a first $\chi^2$ per trace |
| 2 | Average the traces that pass a $\chi^2$ cut → the template |
| 3 | Fit every trace with the template: height, offset, time shift; χ²-cut $G \le 2$ |
| 4 | Temperature correction (thesis ch. 3.4) |
| 5 | Gain-drift correction (thesis ch. 3.5) |
| 6 | Line width, comparison with fleischmann, and what could not be done |

Unlike fleischmann and zscore_minuit, there is **no loop**: each step runs once.

Click a step's title to open or close it.

---

## Step 1 — Compare every trace with the median trace

### The idea

Same basic assumption as the other methods: **every pulse has the same shape**, only its height (and a little its
arrival time) differs. The method first needs a good template. To build it, it first has to find the traces that
really look like a typical pulse. That is what step 1 does.

### 1a. The data and the median trace

There are $N = 9665$ traces of $n = 16384$ samples $s_i[j]$. From the first $L_b = 3275$ samples (the pulse-free
region, before the pulse starts rising) every trace gets a **baseline** $b_i$ (average level, typically 32 994 ADC) and
a **noise** $\sigma_i$ (spread around it, typically 6.7 ADC):
$$
b_i = \frac{1}{L_b}\sum_{j<L_b} s_i[j], \qquad
\sigma_i = \sqrt{\frac{1}{L_b}\sum_{j<L_b}\big(s_i[j]-b_i\big)^2} .
$$
Baseline-subtracted traces are $x_i[j] = s_i[j] - b_i$.

The **median trace** is, sample by sample, the median over all traces:
$$ m[j] = \operatorname*{median}_{i}\; x_i[j] . $$
It peaks at 12 972 ADC (sample 5238). The median ignores odd traces (pile-up, other lines), so it is a clean
"typical pulse", but it has not been lined up in time.

### 1b. Fit every trace with a scaled median trace

Each trace is compared with $A\cdot m[j]$: the median trace, only made taller or shorter. No offset, no time shift.
The best scale factor (least squares) has a closed form:
$$ A^{(1)}_i = \frac{\sum_j x_i[j]\, m[j]}{\sum_j m[j]^2} \qquad (\text{typically } 1.004;\ 1\%–99\%: 0.93 – 1.06) . $$

### 1c. How well does it match: the first $\chi^2$

$$
\chi^2_{\text{red},i} = \frac{1}{n-1}\;
\frac{\sum_j \big(x_i[j] - A^{(1)}_i\, m[j]\big)^2}{\sigma_\text{px}^2 + \big(A^{(1)}_i\big)^2\,\sigma_m^2}
$$

- The numerator is the misfit added over all samples.
- The denominator is the expected noise per sample: the detector's typical noise $\sigma_\text{px}$ = 6.71 ADC (the
  **median** of all traces' $\sigma_i$), plus the (tiny) noise of the median trace itself, $\sigma_m$ = 0.087 ADC (the
  spread of $m$ in the pulse-free region), scaled with the trace.
- $n - 1$: one fitted number ($A$).

If a trace were exactly "scaled median + noise", $\chi^2_\text{red} \approx 1$. Result: median **1.19**
(5% – 95%: 0.98 – 7.6). Values above 1 come from everything the simple comparison cannot follow: the arrival time
(about ±0.8 samples, on a rise of tens of ADC per sample), pulse-shape changes with temperature, a second pulse,
a sloped baseline, extra noise.

<details>
<summary>Why one noise level for all traces (and what went wrong with each trace's own noise)</summary>

The thesis divides by the median noise of the whole pixel, so that the $\chi^2$ of different traces (and pixels) can
be compared with one cut. A trace with more noise than usual then simply gets a larger $\chi^2$ and fails the cut.

The notebook divided by each trace's **own** noise $\sigma_i$, measured in the pulse-free region. Normally that is
6.7 ADC. But if a trace has a pulse **inside** that region (an earlier pulse, at about sample 1300), its "noise"
becomes the size of that pulse: about **13 000 ADC**. Divided by $13\,000^2$ instead of $6.7^2$, even a very bad
misfit gives a tiny $\chi^2_\text{red}$ (about 0.3). In the old run 4 such traces (2962, 3959, 8520, 8736; open them in
the **Traces** tab) had the smallest $\chi^2_\text{red}$ of all and went into the template.

Now none of them passes, and no passing trace has a baseline noise above 7.5 ADC.
</details>

**End of step 1.** Every trace has $\chi^2_{\text{red},i}$. **Method plots → "# traces with reduced χ² ≤ threshold"**
shows how many traces pass for every possible cut.

<p class="muted small">In the code: "Step 1" in <code>run()</code> in <code>ampfit/methods/katherina.py</code>;
baselines and σ come with the data set (<code>load_dataset</code> in <code>ampfit/data.py</code>).</p>

---

## Step 2 — Average the traces that pass the cut → the template

### 2a. The cut

A trace is used for the template if
$$ \chi^2_{\text{red},i} \le 1.05 \qquad (\text{parameter } \texttt{chi2\_threshold}) . $$
**2260 of 9665 traces (23%) pass.** The cut is tight (the median is 1.19), so only the traces that match the median
trace best are kept. (With each trace's own noise, 2255 passed; about 750 traces differ between the two sets.)

<details>
<summary>How this relates to the thesis</summary>

The thesis picks **one well-behaved pulse by hand** as the reference and keeps the pulses of the calibration line
that deviate from it by less than a "rough 2σ criterion". We cannot pick by hand, so the median trace plays the role
of the reference (a typical, clean pulse), and the χ² cut is the deviation test, as in Katherina's own notebook.
This cut only decides which traces build the template; the clean events of the analysis come from step 3d.
</details>

### 2b. The template

The passing traces are averaged sample by sample, baseline-subtracted, **as they are** (not lined up in time, not
scaled):
$$ T[j] = \frac{1}{N_\text{pass}} \sum_{i\ \text{passes}} x_i[j] . $$

Its **height** is the largest distance from its own pulse-free average:
$$ H = T[j_\text{peak}] - \frac{1}{L_b}\sum_{j<L_b} T[j] = 12\,939.2 \ \text{ADC at sample } 5229 . $$
The template is **not** divided by its height (unlike in the other methods): it stays in ADC counts, and $H$ is used in
step 3 to turn the fitted scale factor into ADC.

<details>
<summary>The template's pulse-free region is flat now</summary>

An average, unlike the median, is pulled by every trace in it. With the 4 odd traces of the step-1 box in it, the
template's pulse-free region went from **−29 ADC** at sample 0 to **+22 ADC** at sample 1600. Every trace was then
fitted with this bent shape, which cannot match a flat baseline, and the final $\chi^2/(n-3)$ was 4.5.

Without them the pulse-free region stays within **±0.55 ADC** of 0 (see **Method plots → "Template"**), and the final
$\chi^2/(n-3)$ is 1.02 (step 3c).
</details>

<p class="muted small">In the code: "Step 2" in <code>run()</code> in <code>ampfit/methods/katherina.py</code>.</p>

---

## Step 3 — Fit every trace with the template

### 3a. The model

Every raw trace (not baseline-subtracted) is fitted with
$$ s_i[j] \approx a\; T[j - k] + c , $$
- $a$ — the scale factor (about 1);
- $c$ — an offset, so the baseline is fitted together with the pulse (it absorbs $b_i$);
- $k$ — a time shift between −50 and +50 samples (parameter `max_shift`), found in whole samples first and then
  refined in fractions of a sample (3b). When shifting, the template's first or last value is repeated at the edges
  (no wrap-around).

Each sample counts equally (an ordinary least-squares fit).

### 3b. How the fit is done

For a **fixed** shift $k$ the model is a straight line in the template values, so $a$ and $c$ have the usual
closed-form least-squares solution:
$$
a_k = \frac{n\sum_j T_k s - \sum_j T_k \sum_j s}{n\sum_j T_k^2 - \big(\sum_j T_k\big)^2},
\qquad
c_k = \frac{\sum_j s - a_k\sum_j T_k}{n},
$$
with $T_k[j] = T[j-k]$. This is computed for all 101 whole-sample shifts, and the shift $k_0$ with the **smallest
sum of squared residuals** (RSS) wins.

**Refinement between samples** (thesis, parameter `frac_step` = 0.01). Around $k_0$, shifts from $k_0 - 1$ to
$k_0 + 1$ are tried in steps of 0.01 sample. A template shifted by $k + f$ ($0 \le f \le 1$) is read between two samples
by a straight line (linear interpolation):
$$ T_{k+f}[j] = (1-f)\,T_k[j] + f\,T_{k+1}[j] . $$
For each of these shifts $a$ and $c$ again follow from the closed form above, and the one with the smallest RSS wins.
(The sums $\sum T_{k+f}$, $\sum T_{k+f}^2$, $\sum T_{k+f}\,s$ are combinations of the whole-sample sums, so this costs
almost nothing.)

The amplitude in ADC counts is
$$ A_i = a_i \cdot H . $$

### 3c. What comes out

| | typical | spread |
|---|---|---|
| amplitude $A$ | 12 971 ADC | middle 50%: 12 960 – 12 985; 1% – 99%: 12 021 – 13 658 |
| shift $k$ | 0.00 samples | ±0.77 samples (robust spread); 80% within ±1 sample; 79 traces at the edge (±50) |
| $\chi^2/(n-3)$ | 1.02 | 5% – 95%: 0.95 – 5.2 |

$\chi^2_i = \sum_j r_i[j]^2/\sigma_\text{px}^2$ with the residual $r_i = s_i - a_i T_{k_i} - c_i$. The thesis calls
almost the same number the goodness of fit, $G_i = \text{RSS}_i/(n\,\sigma_\text{px}^2)$ (stored as column `G`).

- **The shifts are real timing**, now in fractions of a sample: correlation **0.999** with zscore_minuit's shifts
  (0.994 with whole samples only).
- **$\chi^2$ close to 1** for most traces: the clean template (step 2 box) describes the traces down to the noise.

### 3d. The χ²-cut: $0 \le G \le 2$

As in the thesis, the events with
$$ 0 \le G_i \le 2 \qquad (\text{parameter } \texttt{g\_max}) $$
are the well-matched x-ray hits: **8758 of 9665 traces (91%)**. They are the method's **clean** set: the temperature
and gain-drift corrections (steps 4 – 5) are fitted on them. The 907 others have a shape the template does not
describe (pile-up, a pulse in the pre-trigger region, …). As for every method, the reported spectrum still contains
**all** traces (the thesis would leave the 907 out; for the line width this hardly matters, since they lie mostly
outside the peak).

<p class="muted small">In the code: "Step 3" in <code>run()</code> in <code>ampfit/methods/katherina.py</code>.
The Traces tab draws $c_i + a_i\,T[j - k_i]$.</p>

---

## Step 4 — Temperature correction (thesis ch. 3.4)

The pulse height depends on the detector temperature. The thesis measures it with dedicated **temperature
channels**: each time an event is recorded, the temperature channel is read out too (co-triggered), and the mean of
its pre-trigger region is the **temperature information** of that moment. Our file has this as **T4**, with its age
**T4dt** (time since the reading).

### 4a. Which readings exist

| readings | events | time |
|---|---|---|
| **co-triggered** (age below 1 ms): the reading belongs to this event | 2722 | 8 – 2816 s |
| placeholder value 44 (no reading) | 1313 | 2817 – 4039 s |
| an old reading reused (age up to ~1000 s), 73 distinct values | 1400 | mostly 3600 – 5266 s |
| one stale value 41 170 repeated | 4230 | 5268 – 9556 s |

So real temperature information exists only for the **first 47 minutes**, and there almost every event has its own
reading. Only the co-triggered readings are used; one of them (more than 25% away from the median, e.g. 6 361) is
dropped as non-physical (the thesis inspects the time series by eye for such jumps). See **Method plots →
"Temperature information vs. time"**.

### 4b. Hold-off

A reading taken shortly after a pulse shows a locally **heated** detector, not its real temperature. The thesis
drops readings that come less than a **hold-off** time after a detected pulse in the temperature channel. We cannot
see pulses in the temperature channel, only in this pixel, so a reading is dropped if **this pixel** had an earlier
event less than the hold-off before it.

Like the thesis (fig. 3.14a), the hold-off is chosen by scanning it and taking the best resolution
(**Method plots → "hold-off scan"**): **0.1 s**, which keeps 2468 of the 2721 readings. Without any hold-off the line
is much wider (65 eV instead of 53): readings right after another pulse really are disturbed. With longer hold-offs
too many readings are lost (the thesis found 300 ms, matching its detector's thermalisation time).

### 4c. A temperature for every event: spline

The kept readings are joined by a **natural cubic spline** over time (a smooth curve through all points, straight at
the two ends), and every event between the first and the last reading gets the temperature
$T_i = \text{spline}(t_i)$. That is **2805 events**; events after 2816 s get no temperature and no correction.

### 4d. Linear fit and correction

On the **calibration-line events** (clean, $G \le 2$, and within ±75 ADC of the median amplitude, parameter
`line_window_adc`: 2383 events) a straight line is fitted by ordinary least squares,
$$ A_i \approx c_0 + c_1\,T_i , $$
and every amplitude is divided by it (thesis eq. 3.8):
$$ A_i^\text{temp} = \frac{A_i}{c_0 + c_1 T_i}\;\cdot\;\operatorname{med}(A_\text{line}) . $$
(The last factor only brings the result back to ADC counts; the energy calibration of step 6 removes any scale
anyway.) Result: $c_1 = -0.00774$ ADC per T4 unit, correlation −0.94 (**Method plots → "Raw amplitude vs.
temperature"**). After this step the line is **52.8 ± 1.0 eV** wide (2805 traces).

<details>
<summary>Why this is worse than the temperature correction of the other methods (46.8 eV with the same amplitudes)</summary>

The shared correction of the other methods uses each event's **own** reading, fits the line **robustly** (outliers
get weight 0), and has no hold-off. The thesis way differs in two points that cost resolution here:

- the hold-off replaces 253 events' own readings by the spline between their neighbours, which follows the
  event-to-event temperature less well;
- the ordinary least-squares fit is pulled by the outliers that remain.

With the same katherina amplitudes the shared correction gives 46.8 eV, the thesis correction 52.8 eV. In the
thesis, a missing reading was the normal case (the spline fills gaps between readings); here almost every event has
its own, so the spline cannot add much.
</details>

<p class="muted small">In the code: <code>temperature_correct()</code> in <code>ampfit/thesis.py</code>, called at the
end of <code>run()</code> in <code>ampfit/methods/katherina.py</code>. Stored columns: <code>amplitude_temp</code>,
<code>T_thesis</code>.</p>

---

## Step 5 — Gain-drift correction (thesis ch. 3.5)

Besides the detector temperature, the **electronics** (SQUID, ADC) drift slowly. The thesis corrects this **after**
the temperature correction, piecewise in time, with a calibration line.

### 5a. The correction

The time of the measurement (with temperature-corrected events: 8 – 2816 s) is cut into intervals of length
$\Delta t$. In each interval, the mean amplitude of the **calibration events** (temperature-corrected, $G \le 2$, within
±4 robust σ of the line: 2313 events) is computed, and every amplitude in that interval is scaled so that this mean
equals the mean over the whole time (thesis eq. 3.9):
$$ \tilde A_i = A_i^\text{temp}\;\frac{\langle A^\text{temp}\rangle_\text{all}}{\langle A^\text{temp}\rangle_{\Delta t\ \ni\ t_i}} . $$

### 5b. Choosing the interval

Short intervals follow fast changes but have few events, so their mean is noisy; long intervals miss changes. As in
the thesis (appendix A.6), the resolution is computed for many $\Delta t$ and fitted with
$$ R(\Delta t) = \frac{a_2}{\Delta t} + a_1\,\Delta t + a_0 , $$
whose minimum gives $\Delta t$ (**Method plots → "Gain drift: averaging interval scan"**). Here:
$R = 17.2/\Delta t + 0.0047\,\Delta t + 37.4$ eV, minimum at **61 s** (47 intervals of ~50 events).

After this step the line is **38.2 ± 0.8 eV** wide: this is the thesis' final resolution (**T + gain drift** button).

<details>
<summary>How much of this gain is real? (only one line here)</summary>

The thesis takes the interval means from one line (Mn Kα, 6 keV) and measures the resolution on another (Mo Kα1,
17.5 keV). We have only the 122 keV line, so the same events set the correction and are measured, which makes the
result look a little better than it is.

Check: interval means from the even-numbered events only, resolution measured on the odd-numbered ones: **41.1 eV**
(the same correction from all events, measured on the odd ones: 40.5 eV). The even half has only half the events
per interval, so this check is a bit pessimistic. The real gain is therefore about **10 – 12 eV** (from 52.8), not an
artifact: the amplitude still changes on a scale of minutes after the temperature correction
(**Method plots → "Corrected amplitude vs. time"**). That the thesis finds drifts on 1 – 5 h scales and we on ~1
minute means that here the "gain drift" mostly takes up what the temperature reading misses.
</details>

<p class="muted small">In the code: <code>gain_drift_correct()</code> and <code>corrections()</code> in
<code>ampfit/thesis.py</code>. Stored column: <code>amplitude_final</code>.</p>

---

## Step 6 — Line width, comparison, and what could not be done

### 6a. Line width and energy scale

Same for every method: histogram (bin width chosen automatically, Shimazaki–Shinomoto, 0.25 – 8 ADC), Gaussian fitted
to the peak only ($\mu \pm 2.5\sigma$, re-centred 3 times), integrated over each bin, Poisson errors;
$\text{FWHM} = 2.3548\,\sigma$; $E = A \cdot 122\ \text{keV}/\mu$ (about 9.40 eV per ADC).

| version (button) | traces | FWHM (ADC) | FWHM at 122 keV |
|---|---|---|---|
| raw | 9665 | 23.96 ± 0.25 | 225 eV |
| drift-corrected (shared, linear in event number; not thesis) | 9665 | 21.33 ± 0.24 | 201 eV |
| temperature-corrected (thesis, step 4) | 2805 | 5.61 ± 0.10 | 52.8 ± 1.0 eV |
| **T + gain drift** (thesis, step 5) | 2805 | 4.07 ± 0.08 | **38.2 ± 0.8 eV** |

### 6b. Comparison with fleischmann

Each method with its own corrections: katherina (thesis) **38.2 eV**, fleischmann (shared temperature correction)
**42.2 eV**. But the corrections differ, so this does not compare the amplitude methods. Swapping them:

| corrections | katherina amplitudes | fleischmann amplitudes |
|---|---|---|
| shared temperature correction | 46.8 ± 0.9 eV | **42.2 ± 0.8 eV** |
| thesis temperature correction | 52.8 ± 1.0 eV | 51.0 ± 1.0 eV |
| thesis temperature + gain drift | 38.2 ± 0.8 eV | **36.5 ± 0.7 eV** |

(fleischmann with the thesis corrections: its $\chi^2/n \le 2$ plays the role of $G \le 2$; gain-drift interval 45 s.)
With the same corrections, **fleischmann's amplitudes are 2 – 5 eV better**. The thesis' gain-drift step is what
makes the biggest difference, for both methods.

### 6c. What the thesis does that we cannot do here

- **ADC linearisation** (ch. 3.1): needs the measured INL curve of the ADC channel.
- **Choosing the best of several temperature channels** for each pixel: we have only T4.
- **Hold-off against pulses in the temperature channel**: we only see this pixel's pulses (4b).
- **Temperature for events after 2816 s**: no readings exist there.
- **Separate lines for correcting and measuring**, **coincidence analysis**, **non-linearity calibration** with
  several lines, **line-shape fits** (ch. 3.3, 3.6): we have one line of one pixel.
- **Leaving the events with $G > 2$ out** of the spectrum: our rule is to show all traces (3d).

<p class="muted small">In the code: <code>Run.finalize()</code> in <code>ampfit/results.py</code> → <code>fwhm_of</code>
in <code>ampfit/common.py</code>; the shared corrections are skipped for <code>amplitude_temp</code> because the method
made its own.</p>
