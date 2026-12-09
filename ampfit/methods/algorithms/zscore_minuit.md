<!-- standalone: this page does not get the shared _common.md appended; shared steps are explained where they are used -->
# Z-score + MINUIT — how our implementation works

This page follows what our implementation does, **in the order it happens** when you start a run. Boxes marked
**▸** open a side explanation. Code names are given in small grey text only so you can find things. Numbers are from
the current zscore_minuit run (20261130-164837).

## The steps

| # | What happens |
|---|---|
| 1 | Describe the median pulse with a formula (8 numbers) → the starting shape |
| 2 | Fit every trace with that fixed shape: height, offset, time shift |
| 3 | Decide which traces are clean, and whether to stop |
| 4 | Rebuild the shape from the clean traces (then back to step 2) |
| 5 | Fit every trace again with **all 8 numbers free** (MINUIT) → the amplitude |
| 6 | After the method: drift and temperature correction, energy scale, FWHM |

Steps 2 – 4 are a loop that only finds a good shape and the clean traces. The amplitude that is reported comes from
step 5.

Click a step's title to open or close it.

---

## Step 1 — Describe the median pulse with a formula

### The idea

Instead of using an average pulse as a table of numbers (like fleischmann and katherina), this method describes the
pulse with a **formula** with a few parameters. In the last step every trace gets its own parameters, so the shape is
allowed to change a little from pulse to pulse (for example with temperature).

### 1a. The data and the median pulse

There are $N = 9665$ traces of $n = 16384$ samples $s_i[j]$. From the first $L_b = 3275$ samples (pulse-free) every
trace gets a **baseline** $b_i$ (average level, typically 32 994 ADC) and a **noise** $\sigma_i$ (spread around it,
typically 6.7 ADC). The **median pulse** is, sample by sample, the median of all baseline-subtracted traces
$x_i[j] = s_i[j] - b_i$. It peaks at 12 972 ADC.

### 1b. The pulse formula ("full model")

$$
f(t) = c + A_0\Big[\, -e^{-\Delta/\tau_r} \;+\; a_1\, e^{-\Delta/\tau_1} \;+\; (1-a_1)\, e^{-(\Delta/\tau_2)^{\beta}} \Big],
\qquad \Delta = t - t_0 \ge 0 ,
$$
and $f(t) = c$ before the pulse starts ($t < t_0$). The 8 parameters:

| parameter | meaning | value fitted to the median pulse |
|---|---|---|
| $t_0$ | when the pulse starts (sample) | 3821.5 |
| $A_0$ | overall size (ADC) | 15 487 |
| $c$ | offset (baseline level) | −0.06 |
| $\tau_r$ | rise time (samples) | 423 |
| $a_1$ | share of the fast decay | 0.469 |
| $\tau_1$ | fast decay time (samples) | 5 254 |
| $\tau_2$ | slow decay time (samples) | 12 853 |
| $\beta$ | "stretch" of the slow decay (1 = plain exponential) | 1.58 |

The three terms add up to exactly 0 at $\Delta = 0$ ($-1 + a_1 + 1 - a_1$), so the pulse starts smoothly from the
baseline. $A_0$ is **not** the pulse height: the bracket peaks at about 0.84, so the height is about
$0.84 \times A_0$.

<details>
<summary>How the formula is fitted to the median pulse (starting values, then two fits)</summary>

A fit with 8 free parameters needs good starting values. They are read off the median pulse $m$:

1. **Peak**: height $H$ = 12 972 ADC at sample 5238.
2. **Start**: the first sample above 2% of $H$: sample 3840. **Time to peak**: $t_p$ = 5238 − 3840 = 1398 samples.
3. **Decay time** $\tau_1$: in the tail (from $2\,t_p$ beyond the peak to the end) the pulse is close to one exponential,
   so a straight line through $\log m[j]$ against $j$ gives $\tau_1 = -1/\text{slope}$ = 8 485 samples.
4. **Rise time** $\tau_r$: for a simple pulse $e^{-t/\tau_1} - e^{-t/\tau_r}$ the peak is at
   $t_p = \frac{\tau_r\,\tau_1}{\tau_1 - \tau_r}\ln\frac{\tau_1}{\tau_r}$. Solving this for $\tau_r$ gives 451 samples.
5. **Size**: $A_0 = H / (e^{-t_p/\tau_1} - e^{-t_p/\tau_r})$ = 16 150.

Then two least-squares fits to the median pulse (every sample counts equally):

- first a simpler formula with one decay, $A_0\,[\,e^{-(\Delta/\tau_1)^\beta} - e^{-\Delta/\tau_r}\,] + c$
  → $t_0$ = 3823.4, $\tau_r$ = 409, $\tau_1$ = 9 641, $\beta$ = 1.16;
- then the full formula, starting from that with $a_1 = 0.2$, $\tau_1 \to \tau_1/3$, $\tau_2 \to \tau_1$ → the values
  in the table above.

Allowed ranges: $t_0$ within ±200 samples of its start value (parameter `t0_window`), $\tau_r$ 1 – $10^5$,
$a_1$ 0 – 1, $\tau_1, \tau_2$ 1 – $10^6$, $\beta$ 0.3 – 3.
</details>

<p class="muted small">In the code: <code>median_pulse_start()</code> and <code>fit_shape()</code> in
<code>ampfit/methods/_shape.py</code>; the formula is <code>full_model</code> / <code>shape_full</code> in
<code>ampfit/models.py</code>.</p>

---

## Step 2 — Fit every trace with the fixed shape

The shape parameters ($\tau_r, a_1, \tau_1, \tau_2, \beta$) are now held fixed. Each trace only gets its own
**height** $A$, **offset** $c$ and **time shift** $s$.

### 2a. The model

The shape is divided by its own peak value (found on a fine grid of 0.05 samples), so that it peaks at exactly 1:
$S(\Delta)$. Then each baseline-subtracted trace is fitted with
$$ x_i[j] \approx c + A\; S\big(j - t_0 - s\big) , $$
where $t_0$ is the start time of step 1 and $s$ the trace's own shift. Because $S$ peaks at 1, **$A$ is the pulse
height in ADC**. Every sample counts equally (ordinary least squares).

### 2b. How the fit is done

1. For each **whole-sample** shift $s = -50 \dots +50$ (parameter `max_shift`), $A$ and $c$ have a closed-form
   least-squares solution (a straight-line fit in the shape values), and the sum of squared residuals $R(s)$ follows.
2. The shift with the smallest $R$ is $s_0$. A **parabola** through $R(s_0-1)$, $R(s_0)$, $R(s_0+1)$ gives the minimum
   between samples, $s = s_0 + \delta$ ($\delta$ limited to ±1).
3. At that $s$, $A$ and $c$ are computed once more.

Two numbers are kept for step 3: $\chi^2_i = \sum_j r_i[j]^2/\sigma_i^2$, and the **largest residual**
$\max_j r_i[j]$ (a second pulse on the trace shows up as a large positive value).

### 2c. What comes out (last round)

- **Shifts**: typical spread ±0.78 samples (robust); 79% of traces within ±1 sample; 79 traces at the edge (±50).
  This is the real scatter of the arrival times.
- $\chi^2/(n-3)$: median **5.7**: the formula does not follow the pulse perfectly (see step 5c).

<p class="muted small">In the code: <code>fit_traces()</code> and <code>make_unit_shape()</code> in
<code>ampfit/methods/_shape.py</code>.</p>

---

## Step 3 — Decide which traces are clean, and whether to stop

Step 4 rebuilds the shape from the traces themselves, so bad traces must be kept out. Every trace gets a yes/no label
**clean**. (All traces still get an amplitude; the reported spectrum always uses all of them.)

### 3a. The ruler: the robust z-score

$$
z(v_i) = \frac{v_i - \operatorname{med}(v)}{1.4826\cdot\operatorname{MAD}(v)},
\qquad \operatorname{MAD}(v) = \operatorname{med}\,\big|v - \operatorname{med}(v)\big| .
$$
Median and MAD only look at the middle of the distribution, so the outliers cannot hide themselves by inflating the
spread; $1.4826\cdot\text{MAD}$ equals the standard deviation for Gaussian values. A trace fails a test when its $z$ is
beyond **5** (parameter `z_cut`).

### 3b. The six tests (last round)

| test | value per trace | fails if | traces |
|---|---|---|---|
| noisy baseline | baseline noise $\sigma_i$ | $z > 5$ | 87 |
| sloped baseline | slope of a straight line through the pulse-free region | $\lvert z\rvert > 5$ | 90 |
| pile-up | largest residual (step 2b) | $z > 5$ | 500 |
| χ² outlier | $\chi^2_i$ (step 2b) | $z > 5$ | 606 |
| amplitude outlier | $A_i$ (step 2) | $\lvert z\rvert > 5$ | 2087 |
| shift at edge | $s_i$ | $\lvert s\rvert \ge 49$ | 79 |

**7462 of 9665 traces (77%) are clean.** The amplitude test uses the raw amplitude, before any temperature
correction, so it also removes traces taken at an unusual temperature. Fewer traces are flagged as pile-up than in
fleischmann (500 vs. 1583) because here every trace has a sizeable misfit on the rise (step 5c), which widens the
"typical" largest residual and so raises the threshold.

### 3c. Stop, or another round?

Compare this round's clean labels with the previous round's. If fewer than **0.2%** of the traces changed (parameter
`stable_fraction`, fewer than 19 traces), stop; also stop after round 4 (`n_iter_max`). Round 0 never stops.

| round | shape used | clean | changed | decision |
|---|---|---|---|---|
| 0 | fitted to the median pulse (step 1) | 7463 | — | continue → step 4 |
| 1 | refitted to 7463 aligned clean traces (step 4) | 7462 | 1 | **stop** |

<p class="muted small">In the code: <code>iterate_clean()</code> in <code>ampfit/methods/_shape.py</code>, using
<code>standard_flags()</code> and <code>clean_from_flags()</code> in <code>ampfit/common.py</code>.</p>

---

## Step 4 — Rebuild the shape from the clean traces

### 4a. Line up and average

For every clean trace, subtract its fitted offset $c_i$ (which includes the baseline), move it back by its fitted
shift $s_i$ (reading between samples with a straight line), and average:
$$ \bar x[j] = \frac{1}{N_\text{clean}}\sum_{i\,\in\,\text{clean}} \big(s_i[j + s_i] - c_i\big) . $$

### 4b. Refit the formula

The 8-parameter formula of step 1 is fitted again, now to $\bar x$, starting from the previous values. In this run the
change is tiny ($\tau_1$: 5 254 → 5 244, $\tau_2$: 12 853 → 12 846, $\beta$: 1.5755 → 1.5745, the others even less):
the median pulse was already a good description. Then back to step 2 with the new shape.

<p class="muted small">In the code: <code>build_template()</code> and <code>fit_shape()</code> in
<code>ampfit/methods/_shape.py</code>.</p>

---

## Step 5 — Fit every trace with all 8 parameters free (MINUIT)

### 5a. The fit

Now every raw trace $s_i[j]$ is fitted with the full formula of step 1, with **all 8 parameters free**, by
minimising
$$ \chi^2_i = \sum_{j=0}^{n-1} \frac{\big(s_i[j] - f(j;\ t_0, A_0, c, \tau_r, a_1, \tau_1, \tau_2, \beta)\big)^2}{\sigma_i^2} . $$
Every sample counts equally, with the trace's baseline noise $\sigma_i$ as its error. The minimiser is **MIGRAD** from
the MINUIT package (a gradient-based search); if it reports the fit as not valid, it is run once more.

**Starting values** come from the last round of step 2: $t_0$ = shape start + the trace's shift; $c$ = its offset;
$A_0$ = its height / 0.84 (the bracket's peak); the shape parameters from step 4. **Limits**: $t_0$ within ±200
samples of its start, $A_0 \ge 0$, the shape parameters in the ranges of step 1.

The fits run in parallel (16 at a time); all 9665 took about **55 minutes**. 9643 fits are valid; the 22 others are
flagged ("MINUIT fit invalid").

### 5b. The amplitude

The amplitude is the **highest point of each trace's own fitted curve above its offset**:
$$ A_i = A_{0,i} \cdot \max_{\Delta}\Big[-e^{-\Delta/\tau_{r,i}} + a_{1,i} e^{-\Delta/\tau_{1,i}} + (1-a_{1,i}) e^{-(\Delta/\tau_{2,i})^{\beta_i}}\Big] , $$
with the maximum found sample by sample and then refined between the neighbouring samples. Because each trace has its
own shape parameters, this is "the height of this pulse" even when its shape differs slightly from the others.
Typical value 12 974 ADC (middle 50%: 12 963 – 12 987).

### 5c. What comes out

Spread of the parameters over the clean traces (5% – 95%):

| | $t_0$ | $\tau_r$ | $a_1$ | $\tau_1$ | $\tau_2$ | $\beta$ |
|---|---|---|---|---|---|---|
| range | 3820.1 – 3822.7 | 422.3 – 424.1 | 0.445 – 0.489 | 5 083 – 5 392 | 12 717 – 12 964 | 1.553 – 1.596 |

$\tau_1$, $\tau_2$, $a_1$ and $\beta$ trade off against each other (they all describe the slow decay); see
**Method plots → "beta vs. tau_2"**.

$\chi^2/(n-8)$: median **5.6** (5% – 95%: 4.9 – 6.5), not 1. The misfit is not spread over the trace: for typical
clean traces the squared residual is about 1× the noise in the pulse-free region, 2.6× on the early decay, 1.7× in
the tail, but **about 80× on the rise (samples 3800 – 4600)**. The formula cannot follow the start of the pulse
closely; the residual there is typically ±60 ADC. You can see it in the **Traces** tab (residual plot under the
trace).

<p class="muted small">In the code: <code>fit_one()</code> inside <code>run()</code> in
<code>ampfit/methods/zscore_minuit.py</code> (iminuit <code>Minuit</code> + <code>LeastSquares</code>).</p>

---

## Step 6 — After the method: corrections, energy scale and FWHM

This step is the same for every method. It makes the three versions of the amplitudes that you choose with the
**Raw / Drift-corrected / Temperature-corrected** buttons and measures the width of the 122 keV line for each.
The two corrections are separate alternatives, both applied to the raw amplitudes (step 5). Both are **fitted on the
7462 clean traces** of step 3 and then applied to all traces.

### 6a. Drift correction

A straight line of amplitude against trace number $e_i$ (order of recording), $A_i \approx c_0 + c_1 e_i$, fitted to
the clean traces; every amplitude is divided by it (scaled to 1 at the clean traces' average trace number):
$$ A_i^\text{drift} = A_i \Big/ \frac{c_0 + c_1 e_i}{c_0 + c_1 \bar e} . $$
Here the change over the whole run is **+0.07%** (10 ADC).

### 6b. Temperature correction

The pulse height depends on the detector temperature, recorded as **T4** (**Diagnostics → "Raw amplitude vs.
temperature reading T4"**; correlation −0.91 for the clean traces). Only **fresh** readings are used (valid
uncertainty, not the placeholder 44, within ±25% of the median, age T4dt at most $10^9$ in the file's time units):
2813 traces. Most others carry the stale value 41170; they get no temperature-corrected amplitude.

On the 2396 traces that are clean and have a usable reading, a straight line $A_i \approx a + b\,(T_i - T_\text{ref})$
is fitted, with $T_\text{ref}$ = 43421.4 (the median of all usable readings, the same for every run), and every
amplitude is moved to $T_\text{ref}$:
$$ A_i^\text{temp} = A_i \cdot \frac{a}{a + b\,(T_i - T_\text{ref})} . $$
The fit is **robust** (Tukey biweight: repeated with weights $(1-u^2)^2$, $u$ = distance to the line /
($4.685\times$ robust spread), weight 0 beyond that); 74 traces get weight 0. Result: $a$ = 12 969.5 ADC,
$b = -0.00783$ ADC per T4 unit; scatter after the correction 2.2 ADC (robust σ).

### 6c. Line width and energy scale

For each version: histogram (bin width chosen automatically, Shimazaki–Shinomoto, 0.25 – 8 ADC), then a Gaussian
fitted to the peak only ($\mu \pm 2.5\sigma$, re-centred 3 times), with the Gaussian **integrated over each bin**
and Poisson errors. $\text{FWHM} = 2.3548\,\sigma$. The line is at 122 keV, so
$E = A \cdot 122\ \text{keV}/\mu$ (about 9.40 eV per ADC).

| version | traces | FWHM (ADC) | FWHM at 122 keV |
|---|---|---|---|
| raw | 9665 | 23.5 ± 0.3 | 221 eV |
| drift-corrected | 9665 | 21.1 ± 0.2 | 198 eV |
| temperature-corrected | 2813 | 4.86 ± 0.09 | **45.7 ± 0.9 eV** |

The same as fleischmann (45.6 eV) within the errors, even though each pulse here gets its own shape: the
pulse-to-pulse shape freedom does not improve the resolution in this data.

<p class="muted small">In the code: <code>Run.finalize()</code> in <code>ampfit/results.py</code> →
<code>drift_correct</code>, <code>temperature_correct</code>, <code>fwhm_of</code> in <code>ampfit/common.py</code>.</p>
