<!-- standalone: this page does not get the shared _common.md appended; shared steps are explained where they are used -->
# Optimal filter (Fleischmann) — how our implementation works

This page follows what our implementation does, **in the order it happens** when you start a run. When a step
relies on a quantity or a sub-calculation that needs its own explanation, it opens in a box right there
(click **▸** to open it). Code names are given in small grey text only so you can find things; you don't need
them to follow. Numbers are from the run **"fleischmann · with thesis gain drift"** (20261209-133046), which uses the
current default settings.

## The steps

| # | What happens |
|---|---|
| **1** | **Starting point:** the data, and a first guess of the pulse shape and of the noise |
| 2 | Fit every trace with the current guess → amplitude, time shift, $\chi^2$ |
| 3 | Decide which traces are "clean", and whether to stop |
| 4 | Build a better pulse shape from the clean traces |
| 5 | Measure the noise spectrum from the clean traces |
| 6 | Repeat 2–5 until the clean set stops changing |
| 7 | After the method: drift and temperature correction, gain drift (thesis), FWHM |

Click a step's title to open or close it.

---

## Step 1 — Starting point

### The idea in one sentence

We assume **every pulse has the same shape** and differs only in **height** $A$ (what we want, it is the energy)
and in **arrival time** $\tau$ (a few samples earlier or later). The method needs two things to work:

1. the **shape** — a template $p[j]$;
2. the **noise** — how strong the noise is at each frequency, $J_k$.

Neither is known at the start, so step 1 makes a rough first guess of both. The loop (steps 2–6) then improves them.

### 1a. The data

There are $N = 9665$ traces. Trace $i$ is a list of $n = 16384$ numbers $s_i[j]$ (ADC counts), $j = 0 \dots 16383$.
The trigger is at sample 4094.

Before the pulse, a trace is flat (about 33 000 ADC) plus noise. We use only the first **$L_b = 3275$ samples**
($j = 0 \dots 3274$, 80% of the part before the trigger) as the "surely pulse-free" region, because the pulse
already starts rising slightly before the trigger.

From that region, two numbers are computed for every trace once, when the data is loaded:

$$
b_i = \frac{1}{L_b}\sum_{j<L_b} s_i[j]
\qquad\qquad
\sigma_i = \sqrt{\frac{1}{L_b}\sum_{j<L_b}\big(s_i[j]-b_i\big)^2}
$$

- $b_i$ — the **baseline**: the level the trace sits at. Typical value 32 994 ADC.
- $\sigma_i$ — the **baseline noise**: how much the trace wiggles around that level. Typical value 6.7 ADC
  (99% of traces between 6.2 and 7.7).

From now on every trace is used **baseline-subtracted**:
$$ x_i[j] = s_i[j] - b_i , $$
so it starts at about 0 and the pulse rises from 0.

### 1b. First guess of the shape: the median pulse

The template is made from the traces themselves. For **every sample position $j$ separately**, take that sample
from all 9665 baseline-subtracted traces and take the **median**:

$$ m[j] = \operatorname*{median}_{i=1\dots N}\; x_i[j] $$

Then two small adjustments:

- shift it so the pulse-free region averages exactly zero: $m[j] \to m[j] - \frac{1}{L_b}\sum_{j<L_b} m[j]$
  (a tiny correction, 0.008 ADC);
- divide by its highest value, so the template has **peak = 1**:
$$ p[j] = \frac{m[j]}{\max_j m[j]} . $$

The median pulse peaks at 12 972 ADC, at sample 5238.

**Why peak = 1:** the model of a trace will be $x[j] \approx A\,p[j-\tau]$. With $p$ peaking at 1, the fitted
$A$ is directly "the pulse height in ADC counts".

<details>
<summary>Why the median, and what is not perfect about this first guess</summary>

**Median instead of average.** Some traces are bad: two pulses on top of each other (pile-up), a pulse from a
different line, a jump. Each of them would pull an average at the samples where it is odd. The median at each
sample is the middle value of 9665 numbers, so a few hundred odd traces hardly move it.

**Not aligned.** The traces are taken as they are, without lining up their arrival times. Pulses that came a few
samples early or late make the rising edge of $m[j]$ a little smeared. This is fine for a first guess, because it
is only used to *find* each pulse's height and time in step 2. Step 4 then rebuilds the template from clean traces
that are lined up using those times.
</details>

### 1c. First guess of the noise: white noise

The method weighs information by **frequency**: it looks at a trace as a sum of waves, $k = 1$ being one full wave
across the whole trace, and higher $k$ being faster wiggles. Where the noise at some frequency is small, that
frequency is trusted more. So it needs the **noise power at each frequency**, $J_k$.

<details>
<summary>The frequency picture: what <i>E</i><sub>k</sub>, <i>P</i><sub>k</sub> and <i>J</i><sub>k</sub> are</summary>

Any list of $n$ numbers can be written exactly as a sum of waves. The **discrete Fourier transform (DFT)** gives
how much of each wave is in it:

$$ E_k = \sum_{j=0}^{n-1} x[j]\; e^{-2\pi i\, jk/n} , \qquad k = 0, 1, \dots, n-1 $$

$E_k$ is a complex number: its size is how strong wave $k$ is, its angle is where the wave's peaks sit.
$k = 0$ is just the sum of all samples (the average level). Wave $k$ completes $k$ cycles over the trace.

For a real-valued trace, frequencies above $n/2$ are mirror copies of those below ($E_{n-k} = E_k^*$), so only
$k = 0 \dots n/2$ are distinct: **8193 frequencies** here.

The same is done to the template: $P_k$ = DFT of $p[j]$. A pulse is slow (a rise over tens of samples, a decay
over thousands), so $P_k$ is large at low $k$ and tiny at high $k$.

**The noise spectrum** $J_k$ is the average power of the noise at frequency $k$:
$$ J_k = \big\langle\, |N_k|^2 \,\big\rangle , $$
where $N_k$ is the DFT of a pure-noise stretch of length $n$ and $\langle\cdot\rangle$ means averaged over many
such stretches.
</details>

At the start no noise spectrum has been measured yet, so the method assumes **white noise**: the same noise at all
frequencies. For white noise with per-sample spread $\sigma$, every frequency has the same power
$J_k = n\,\sigma^2$ (see box). We take $\sigma$ = the typical baseline noise of all traces:

$$
J_k = n \cdot \Big(\operatorname*{median}_i \sigma_i\Big)^2 = 16384 \times 6.71^2 \approx 7.4\times 10^5
\qquad \text{for every } k .
$$

<details>
<summary>Why white noise gives <i>J</i><sub>k</sub> = <i>n σ</i>²</summary>

White noise: every sample is an independent random number with mean 0 and spread $\sigma$. Then
$$ \big\langle |N_k|^2 \big\rangle
   = \Big\langle \Big|\sum_{j} n[j]\, e^{-2\pi i jk/n}\Big|^2 \Big\rangle
   = \sum_{j}\sum_{j'} \big\langle n[j]\,n[j'] \big\rangle\, e^{-2\pi i (j-j')k/n}
   = \sum_j \sigma^2 = n\,\sigma^2 , $$
because $\langle n[j]\,n[j']\rangle$ is $\sigma^2$ when $j = j'$ and 0 otherwise (independent samples). The
result does not depend on $k$: that is what "white" means.
</details>

**What this means for round 0:** with the same $J_k$ at all frequencies, every frequency is trusted equally.
The first fit (step 2, round 0) is then the same as an ordinary least-squares fit of the median pulse to each
trace, sample by sample. Step 5 replaces this flat $J_k$ with the measured noise spectrum, which is very different
from flat (much more noise at low frequencies), and that is where the "optimal" in optimal filter comes from.

### End of step 1

We now have:

| | first guess | improved in |
|---|---|---|
| shape $p[j]$ | median pulse, peak 1 | step 4 |
| noise $J_k$ | flat: $7.4\times10^5$ at every $k$ | step 5 |

With these, the loop starts: **round 0 → step 2**.

<p class="muted small">In the code (<code>ampfit/methods/fleischmann.py</code>, <code>run()</code>): baselines and
σ come with the data set (<code>load_dataset</code> in <code>ampfit/data.py</code>); the median pulse is
<code>chunked_median_pulse</code> (<code>ampfit/common.py</code>); the white-noise start is the line
<code>J = np.full(n_freq, n * np.median(ds.noise_sigma) ** 2)</code>.</p>

---

## Step 2 — Fit every trace with the current guess

In every round of the loop, all 9665 traces are fitted with the current template $p$ and noise spectrum $J_k$.
For each trace this gives three numbers: the **amplitude** $A_i$, the **time shift** $\tau_i$ and a
**goodness of fit** $\chi^2_i$ (plus one helper number for step 3).

### 2a. First: remove the jump at the edges

The fit below works with the DFT, and the DFT treats a trace as if it repeated forever, with its last sample joined to
its first. A trace starts at 0 (before the pulse) but ends at about 29% of the pulse height (the pulse has not
decayed yet, step 4). So to the DFT every trace has a **cliff of about 3 790 ADC** where the end meets the start, and
the template has the same cliff.

To remove it, a **straight line** is subtracted from every baseline-subtracted trace, and from the template, before
anything else: the line that goes from the trace's start level (average of its first 32 samples) to its end level
(average of its last 32 samples):
$$
\tilde x[j] = x[j] - \Big( a + (b - a)\,\frac{j - 15.5}{n - 32} \Big), \qquad
a = \tfrac{1}{32}\textstyle\sum_{j<32} x[j], \quad b = \tfrac{1}{32}\sum_{j \ge n-32} x[j] ,
$$
and in the same way $p \to \tilde p$. Now every trace starts **and** ends at 0, and its copies join smoothly.
Everything below (the fit, $\chi^2$, the residual) uses $\tilde x$ and $\tilde p$; to keep the formulas short the
tilde is left out from here on. (Parameter `edge = "detrend"`; `"wrap"` keeps the cliff, as the original notebook
did.)

<details>
<summary>What the DFT saw before, and what it sees now (and why it matters)</summary>

**Before** (copies of the trace placed end to end, as the DFT sees them):

```
   pulse          pulse          pulse
  /‾‾‾\__        /‾‾‾\__        /‾‾‾\__
 /       ‾‾‾|   /       ‾‾‾|   /       ‾‾‾|
_|          |___|          |___|          |
            ↑              ↑
     cliff: drops from ~3790 ADC straight to 0
```

The cliff is by far the sharpest feature, so the comparison of trace and template was dominated by it. At shift 0
the two cliffs sit on top of each other: a perfect match. At a shift of even one sample they are one sample apart,
and that single sample is wrong by thousands of ADC. So the filter **always chose shift 0** (the filtered trace had a
spike there, about 63 ADC above its neighbours), whatever the real timing. And the cliff's height is the trace's end
level, which contains not only the pulse tail but also wherever the slow baseline wander happened to be at the end:
that leaked into the amplitude.

**Now** (the straight line subtracted):

```
   pulse          pulse          pulse
  /‾‾‾\          /‾‾‾\          /‾‾‾\
 /     ‾‾\__    /     ‾‾\__    /     ‾‾\__
_|          ‾‾‾‾|          ‾‾‾‾|          ‾‾‾
            ↑              ↑
     smooth join: end and start are both 0
```

No cliff, so the comparison is about the pulse itself: rise, peak and decay. The shift is found where the shapes
really line up (correlation 0.98 with zscore_minuit's shifts), and the end level no longer counts on its own.

**Does it bias the amplitude? No.** The same line is removed from the trace and from the template, and a pulse
of height $A$ minus its line is exactly $A$ times (template minus its line). So the fit still compares like with
like and returns $A$. Checked with 8000 simulated traces of known height (12 970 and 6 000 ADC, measured noise,
random timing, with and without a baseline drift): the found amplitudes are off by at most 0.016 ± 0.017 ADC
on average (about 1 ppm, zero within errors). In the real data the line position moved by only 0.1 ADC (12 967.0 →
12 966.9 ADC after the temperature correction), and the 122 keV calibration of each run absorbs it anyway.

**Cost and gain.** The subtracted line also takes a little of the pulse's slowest content away, so the noise-only
limit gets slightly worse (15.6 → 16.2 eV, step 6). But what it removed was mostly disturbance: the measured,
temperature-corrected resolution improved from **45.6 to 42.2 eV** (3.0 ± 1.2 eV, bootstrap over the same traces),
compared with the earlier fleischmann run of 30.11 (20261130-191602, now in the trash), which still had the cliff.
</details>

### 2b. The model, and what "best fit" means

The model of a baseline-subtracted trace is
$$ x[j] = A\; p[j-\tau] \;+\; \text{noise}[j] . $$

An ordinary fit would minimise $\sum_j \big(x[j] - A\,p[j-\tau]\big)^2/\sigma^2$, treating every sample's error as
independent. But the noise of neighbouring samples is **not** independent: there is a lot of slow noise (slow
wandering of the baseline) and less fast noise. The fix is to write the misfit **frequency by frequency**, where
the noise components *are* independent, and divide each by that frequency's own noise power:

$$
\chi^2(A,\tau) \;=\; \sum_{k=0}^{n/2} w_k\;
\frac{\big|\,E_k - A\,P_k\,e^{-2\pi i\,k\tau/n}\,\big|^2}{J_k}
$$

- $E_k$ = DFT of the trace, $P_k$ = DFT of the template (see the frequency box in step 1).
- $P_k\,e^{-2\pi i\,k\tau/n}$ is the DFT of the template **shifted by $\tau$**: a time shift only turns the angle
  of every frequency component, it does not change its size.
- Dividing by $J_k$: a frequency with much noise counts little, a quiet frequency counts a lot.
- $w_k$ are fixed weights (box below): **0** for $k = 0$, **1** for the highest frequency $k = n/2$, **2** for all
  others.

<details>
<summary>The weights <i>w</i><sub>k</sub> = 0, 2, 1, and the link to the ordinary χ²</summary>

**Why 2.** The full DFT has $n$ frequencies $k = 0 \dots n-1$. For a real trace the upper half is a mirror image
of the lower half ($E_{n-k} = E_k^*$), so it carries no new information but does count in the sum. Instead of
summing over all $n$, we sum over $k = 0 \dots n/2$ and count each frequency twice. Only $k = n/2$ has no
mirror partner, so it counts once.

**Why 0 for k = 0.** $E_0 = \sum_j x[j]$ is just the trace's total level. Leaving it out means a constant
offset in the trace does not matter at all, so if the baseline $b_i$ from step 1 is slightly wrong it cannot bias
$A$. In effect the fit has three free things: $A$, $\tau$ and the offset (this is why the degrees of freedom
are $n - 3$).

**The link to the ordinary χ².** For white noise, $J_k = n\sigma^2$, and Parseval's theorem
($\sum_{k=0}^{n-1}|R_k|^2 = n\sum_j r[j]^2$ for any list $r$) turns the formula above into
$$ \chi^2 = \frac{1}{\sigma^2}\sum_j \big(r[j] - \bar r\big)^2 , \qquad r[j] = x[j] - A\,p[j-\tau] , $$
i.e. exactly the ordinary sample-by-sample χ² (with the mean of the residual removed, from $w_0 = 0$). So
round 0, with white noise, is an ordinary least-squares fit. With the measured $J_k$ (from round 1 on), it is
the same idea, but with the correct, correlated noise.
</details>

### 2c. The best amplitude, for every possible shift at once

For a **fixed** shift $\tau$, $\chi^2$ is a parabola in $A$, so its minimum can be written down directly
(set $\partial\chi^2/\partial A = 0$):

$$
A(\tau) \;=\; \frac{1}{D}\sum_{k} w_k\;\mathrm{Re}\!\left[\frac{E_k\,P_k^{*}}{J_k}\;e^{+2\pi i\,k\tau/n}\right],
\qquad
D = \sum_k w_k\,\frac{|P_k|^2}{J_k} .
$$

Read it as: for each frequency, compare the trace with the template ($E_k P_k^*$, large when they agree),
weight by $1/J_k$, add up, and divide by $D$ so that a trace that is exactly $A\cdot p$ gives back $A$.

**This is where the name "filter" comes from.** Seen as a function of $\tau$, this sum is an inverse DFT. So
$A(\tau)$ for **all** shifts is obtained in one go:

1. DFT of the trace → $E_k$;
2. multiply by the fixed **filter** $\varphi_k = P_k^*/J_k$ (the same for every trace);
3. inverse DFT, divide by $D$ → the **filtered trace** $A(\tau)$, one value per shift $\tau$.

In the time domain, steps 2–3 are the trace convolved with one fixed function $g$: the optimal filter. You can see
it in **Method plots → "Optimal filter in the time domain"**, and how much each frequency counts
($|P_k|^2/J_k$, the terms of $D$) in **"Signal-to-noise ratio per frequency"**.

<details>
<summary>Derivation of <i>A</i>(τ)</summary>

Write $Q_k = P_k\,e^{-2\pi i k\tau/n}$ (the shifted template). Expanding $|E_k - A Q_k|^2 = |E_k|^2 - 2A\,\mathrm{Re}(E_k Q_k^*) + A^2|Q_k|^2$:
$$ \chi^2(A,\tau) = \sum_k \frac{w_k}{J_k}\Big(|E_k|^2 - 2A\,\mathrm{Re}(E_k Q_k^*) + A^2 |P_k|^2\Big) $$
($|Q_k| = |P_k|$: the shift does not change the size). Setting the derivative with respect to $A$ to zero:
$$ A(\tau) = \frac{\sum_k (w_k/J_k)\,\mathrm{Re}(E_k Q_k^*)}{\sum_k (w_k/J_k)\,|P_k|^2} , $$
and $Q_k^* = P_k^*\,e^{+2\pi i k\tau/n}$ gives the formula above.
</details>

### 2d. Which shift: the highest point of the filtered trace

Putting $A(\tau)$ back into $\chi^2$ gives
$$ \chi^2_{\min}(\tau) = \sum_k w_k\frac{|E_k|^2}{J_k} \;-\; D\,A(\tau)^2 . $$
The first term does not depend on $\tau$, so **the best shift is where the filtered trace is highest**, and the
amplitude is that highest value.

The search covers shifts from −50 to +50 samples (parameter `max_shift`). First the best whole-sample shift
$\tau_0$ is found (largest $A(\tau)$). Then a **parabola** through the three values around it,
$y_- = A(\tau_0 - 1)$, $y_0 = A(\tau_0)$, $y_+ = A(\tau_0+1)$, gives the top between samples:

$$
\delta = \frac{y_- - y_+}{2\,(y_- - 2y_0 + y_+)} , \qquad
A = y_0 - \frac{(y_+ - y_-)^2}{8\,(y_- - 2y_0 + y_+)} , \qquad
\tau = \tau_0 + \delta .
$$

<details>
<summary>Small print of the peak search</summary>

- $\delta$ is limited to the range −1 … 1. If the three points do not curve downward (no real top), $A = y_0$ and $\delta = 0$.
- If the highest value is at the very edge of the search (±50), the parabola is put around ±49 instead.
  Such a trace ends up with a shift of 49 or more and is marked as bad in step 3 ("shift at edge of scan").
- The filtered trace is computed with the DFT, which treats the trace as periodic: a shift of −3 moves the last
  3 template samples to the front. Thanks to 2a the end and the start are both 0, so this does no harm.
</details>

### 2e. Goodness of fit, and the largest residual

With $A$ and $\tau$ found, the template is shifted by $\tau$ in time (linear interpolation between samples),
and the residual $r[j] = x[j] - A\,p[j-\tau]$ is computed. Two numbers are kept for step 3:

- $\chi^2_i$ — the formula of 2b with that residual. If the model and the noise spectrum are right,
  $\chi^2/(n-3) \approx 1$.
- the **largest residual** $\max_j \big(r[j] - \bar r\big)$ — how far the trace rises above the fitted pulse at its
  worst sample. A second pulse sitting on the trace (pile-up) shows up as a large positive value.

### What comes out (final round)

| | typical | spread |
|---|---|---|
| amplitude $A$ | 12 972 ADC | middle 50%: 12 961 – 12 985; 1%–99%: 12 021 – 13 660 |
| shift $\tau$ | −0.01 samples | ±0.75 samples (robust spread); 78% of traces within ±1 sample; 82 traces at the edge (±50) |
| $\chi^2/(n-3)$ | 1.02 | 5%–95%: 0.99 – 1.27 |
| largest residual | 27 ADC | 90%: below 45 ADC; 99%: below 317 ADC |

- **The shifts are real timing**: the pulses arrive with a scatter of about ±0.75 samples, the same as zscore_minuit
  measures (correlation 0.98). (With the cliff of 2a kept, every shift came out as exactly 0.)
- $\chi^2/(n-3) \approx 1$: with the measured noise spectrum, the template plus noise describes the traces well.

**End of step 2.** Every trace now has $A_i$, $\tau_i$, $\chi^2_i$ and its largest residual → step 3 uses them to
decide which traces are clean.

<p class="muted small">In the code: the line removal of 2a is <code>remove_edge_jump()</code>; <code>optimal_filter()</code> and <code>filter_parts()</code> inside
<code>run()</code> in <code>ampfit/methods/fleischmann.py</code>; the time shift for the residual is
<code>shift_rows</code> in <code>ampfit/common.py</code>. Traces are processed 500 at a time (<code>chunk</code>,
memory only); one round over all traces takes about 11 s.</p>

---

## Step 3 — Decide which traces are clean, and whether to stop

Steps 4 and 5 build the template and the noise spectrum **from the traces themselves**. A bad trace (two pulses
on top of each other, a jump, a pulse from another line) would spoil both. So after each fit, every trace gets a
yes/no label **clean**. Clean traces are used to build things; **all** traces still get an amplitude, and the
reported spectrum and FWHM always use all traces.

### 3a. The ruler: the robust z-score

Every test asks "is this trace's value far from what most traces have?". Far is measured in units of the typical
spread, with a version of the z-score that the outliers themselves cannot distort:

$$
z(v_i) = \frac{v_i - \operatorname{med}(v)}{1.4826\cdot \operatorname{MAD}(v)},
\qquad
\operatorname{MAD}(v) = \operatorname{med}\big|\,v - \operatorname{med}(v)\,\big| .
$$

A trace fails a test when its $z$ is beyond **5** (parameter `z_cut`).

<details>
<summary>Why median and MAD instead of mean and standard deviation</summary>

The usual z-score $(v - \text{mean})/\text{std}$ is computed from all traces, outliers included. A few hundred
traces with a huge χ² make the standard deviation huge, so then nothing looks far away any more, and the
outliers hide themselves.

The median (middle value) and the MAD (the middle value of the distances to the median) only look at the middle
of the distribution, so they do not care how extreme the outliers are. The factor 1.4826 makes
$1.4826\cdot\text{MAD}$ equal to the standard deviation when the values are Gaussian, so $z = 5$ means
"5 standard deviations of the well-behaved traces".
</details>

### 3b. The six tests

A trace is **not clean** if it fails any one of them. Thresholds are for the final round of the current run.

| test | value per trace | fails if | threshold | what it catches | traces |
|---|---|---|---|---|---|
| noisy baseline | baseline noise $\sigma_i$ (step 1) | $z > 5$ | $\sigma_i$ above 7.9 ADC (typical 6.7) | traces with extra noise or a disturbance before the pulse | 87 |
| sloped baseline | baseline slope $m_i$ (straight line through the pulse-free region) | $\lvert z\rvert > 5$ | more than ±0.0027 ADC per sample, i.e. a drift of about ±9 ADC across the pulse-free region | the tail of an earlier pulse still decaying | 90 |
| pile-up | largest residual (step 2e) | $z > 5$ | above 43 ADC (typical 27) | a second pulse sitting on the trace | 1024 |
| χ² outlier | $\chi^2_i$ (step 2e) | $z > 5$ | $\chi^2/(n-3)$ above 1.10 (typical 1.02) | any shape that the template does not describe | 779 |
| amplitude outlier | $A_i$ (step 2) | $\lvert z\rvert > 5$ | outside 12 885 – 13 059 ADC (typical 12 972, spread 17.4) | pulses not from the main line, or far off in temperature | 2079 |
| shift at edge | $\tau_i$ (step 2d) | $\lvert\tau\rvert \ge 49$ | — (no z-score: a fixed rule) | the pulse is not where the search looked | 82 |

Many traces fail more than one test. In the final round **7420 of 9665 traces (77%) are clean**; of the 2245
others, 1178 fail exactly one test (almost all of them the amplitude test: 1105).

A few things to notice:

- The **first two tests use only the pulse-free region**, so their result is the same in every round. The other
  four depend on the fit and can change as the template and noise improve.
- Pile-up and χ² are **one-sided**: only too large is bad. Amplitude and slope are **two-sided**.
- The amplitude test uses the **raw** amplitude, before any temperature correction. The raw line is broadened by
  the temperature changes, so this test also removes traces measured at an unusual temperature (1319 too low,
  760 too high). The template is therefore built from traces near the typical temperature.

### 3c. Stop, or another round?

The loop compares this round's clean labels with the previous round's:

$$ \text{changed} = \#\{\,i : \text{clean}_i \text{ this round} \ne \text{clean}_i \text{ last round}\,\} . $$

- If fewer than **0.2%** of all traces changed (parameter `stable_fraction`: fewer than 19 traces), the clean set
  has settled → **stop**.
- Also stop after round 4 at the latest (parameter `n_iter_max`).
- Otherwise → steps 4 and 5 build a new template and noise spectrum from the clean traces, and the next round
  starts again at step 2.

Round 0 has nothing to compare with, so it never stops: there is always at least one round with a measured template
and noise spectrum.

When the loop stops, **the amplitudes of that last round are the result** (the template and noise are not rebuilt
once more).

In the current run:

| round | template and noise used | clean traces | changed since previous round | decision |
|---|---|---|---|---|
| 0 | median pulse, white noise (step 1) | 7278 | — | continue |
| 1 | built from round 0's 7278 clean traces | 7418 | 152 | continue |
| 2 | built from round 1's 7418 clean traces | 7420 | 4 | **stop** |

**End of step 3.** If the loop continues, the clean traces go to step 4 (new template) and step 5 (new noise
spectrum).

<p class="muted small">In the code: <code>standard_flags()</code> and <code>clean_from_flags()</code> in
<code>ampfit/common.py</code> (shared with exponent_fit_2 and zscore_minuit); the stop rule is in the loop of
<code>run()</code>. The per-test counts of every round are in the <b>Notes &amp; log</b> tab.</p>

---

## Step 4 — Build a better pulse shape from the clean traces

If step 3 decided to continue, the template is rebuilt. The first guess (step 1) was the median of **all** traces,
taken as they are. The new template is the **average of the clean traces, after lining them up in time**.

### 4a. Line up and average

For every clean trace $i$, take its baseline-subtracted samples $x_i[j]$ and move it back by its fitted shift
$\tau_i$ (step 2), so that all pulses start at the same moment. Then average sample by sample:

$$
\bar x[j] = \frac{1}{N_\text{clean}} \sum_{i\,\in\,\text{clean}} x_i[j + \tau_i] .
$$

Since $\tau_i$ is generally not a whole number, $x_i[j+\tau_i]$ is read **between two samples** by drawing a
straight line between them (linear interpolation). At the two ends of the trace, where moving the trace would need
samples that do not exist, the first or last sample is repeated.

### 4b. Same two adjustments as in step 1

$$
p[j] = \frac{\bar x[j] - \frac{1}{L_b}\sum_{j'<L_b}\bar x[j']}{\max(\ldots)}
$$

- subtract the average of the pulse-free region (samples 0 … 3274), so the template is zero before the pulse;
- divide by the peak, so the template peaks at **1** and $A$ stays "pulse height in ADC counts".

The peak value before dividing (12 976 ADC in this run) is kept only for the plots.

<details>
<summary>Average instead of median, and how precise the template is</summary>

**Why an average now.** In step 1 the median was needed because bad traces were still mixed in. Now only clean
traces are used, so the average is safe, and it is the better choice: for Gaussian noise, the average is the
least noisy estimate (the median of many traces has about 25% more noise).

**How noisy is the template.** The noise of each sample of the average is the noise of one trace divided by
$\sqrt{N_\text{clean}}$:
$$ \frac{6.7\ \text{ADC}}{\sqrt{7418}} \approx 0.08\ \text{ADC} \quad\text{per sample}, $$
about $6\times10^{-6}$ of the peak. So the template is practically noise-free compared with a single trace.

**What the template is not.** Each trace is added with its own height, so this is the average of pulses that are
all about 12 970 ADC high but measured at different temperatures. The pulse shape changes slightly with
temperature, so the template is the **average shape**, not the exact shape of every pulse. Whatever differs from
the average shows up in the residual of step 2 (and, partly, in χ²).
</details>

### 4c. What changed compared with the first guess

| | median pulse (step 1) | final template (built from 7418 clean traces) |
|---|---|---|
| peak value | 12 972 ADC | 12 976 ADC |
| peak position | sample 5238 | sample 5236 |
| difference between the two | — | 0.36 ADC on average (rms over all samples); largest 2.1 ADC, at sample 3880, on the rise |

So the two are very close. The template changes most on the **rise** (around sample 3880), where the trace climbs
by tens of ADC per sample: there the lining-up in time matters, and the median of unaligned traces is slightly
smeared.

The template is stored as it is (with its tail still at 29% at the end). The straight line of step 2a is removed
from it each time it is used in step 2.

The shape itself (see **Method plots → "Template (Musterpuls)"**):

- zero (within 0.1 ADC) until about sample 3830, then a sharp start: 890 ADC by sample 3850. The rise from 10% to
  90% of the peak takes from sample 3861 to 4551. At the trigger
  (sample 4094) the pulse is already at 54% of its peak, which is why the pulse-free region stops at 3274;
- peak at sample 5236;
- slow decay: it falls to $1/e$ of the peak only at sample 14629, and at the end of the trace (sample 16383) it is
  still at 29%. The pulse does not finish within the trace.

The arrival times scatter by about ±0.75 samples (step 2), so the lining-up keeps the steep rise sharp. (With the
cliff of step 2a kept, all shifts were 0 and nothing was lined up.)

**End of step 4.** The new template $p$ replaces the old one. Together with the new noise spectrum (step 5), it is
used in the next round of step 2.

<p class="muted small">In the code: <code>build_template()</code> inside <code>run()</code> in
<code>ampfit/methods/fleischmann.py</code>; the shifting by τ is <code>shift_rows</code> in
<code>ampfit/common.py</code>.</p>

---

## Step 5 — Measure the noise spectrum from the clean traces

The second thing rebuilt in each round is the noise spectrum $J_k$: how much noise there is at each frequency $k$
of a full trace. In round 0 it was assumed flat (white). Now it is **measured**.

### 5a. Where to find pure noise

To measure noise you need stretches of data **without a pulse**. Every trace here has a pulse, but its first
$L_b = 3275$ samples (the pulse-free region of step 1) do not. So the noise is measured on that region of every
clean trace. The pulse-free region is about **5 times shorter** than a full trace ($16384 / 3275 = 5.0$); this
matters in 5c.

### 5b. The noise power in the pulse-free region

For every clean trace $i$, take its pulse-free samples $s_i[j]$, $j = 0 \dots L_b - 1$, and:

1. subtract their average, so only the wiggles are left;
2. multiply by a smooth **window** $h_j = \sin^2(\pi j / L_b)$ that is 0 at both ends and 1 in the middle (box below);
3. DFT of length $L_b$, and take the power $|\cdot|^2$ at each frequency;
4. average this power over all clean traces, and divide by $\sum_j h_j^2$:

$$
S(f_m) = \frac{1}{\sum_j h_j^2}\;
\Big\langle\, \Big|\sum_{j<L_b} h_j\,\big(s_i[j]-\bar s_i\big)\, e^{-2\pi i\, jm/L_b}\Big|^2 \Big\rangle_{i\,\in\,\text{clean}} ,
\qquad f_m = \frac{m}{L_b} .
$$

$f_m$ is the frequency in "cycles per sample" ($m$ full waves across the pulse-free region). The division makes $S$
the **noise power per sample**: for white noise of spread $\sigma$ it would be $S = \sigma^2$ at every frequency.
Check: averaged over all frequencies $S$ is 45.3 ADC², and $\sigma^2 = 6.71^2 = 45.0$ ADC².

<details>
<summary>Why the window</summary>

The DFT treats the stretch as if it repeated forever. Where the end joins the start there is usually a jump,
because the baseline has wandered. A jump contains all frequencies, so the strong slow noise would leak into the
high frequencies and make them look noisier than they are. The window brings the stretch smoothly to zero at both
ends, so there is no jump. The price is a small loss of information at the edges, and the division by
$\sum_j h_j^2$ corrects the overall level for it.
</details>

### 5c. From the short region to the full trace

$S$ is known at the frequencies of a 3275-sample stretch, $f_m = m/3275$. The filter needs the noise at the
frequencies of a full 16384-sample trace, $f_k = k/16384$, which are 5 times closer together. Two things are done:

- **In between known points**: $S(f_k)$ is read off by drawing straight lines between the known points on a
  log–log plot (log of $S$ against log of $f$).
- **Below the lowest known point**: the slowest wave the short region can see is one cycle per 3275 samples. The
  full trace also has slower waves, $k = 1 \dots 5$ (one to five cycles per 16384 samples), and the region has no
  information about them. There $S$ is **extrapolated** with a power law $S \propto f^{\,a}$ fitted through the
  7 lowest measured points (parameter `noise_lowf = "powerlaw"`). The fitted $a = -0.38$: the noise keeps growing
  slowly towards low frequencies. (With `"const"`, the lowest measured value would be kept instead.)

Finally, the noise power of a full-trace DFT component is $n$ times the per-sample power (the same factor as for
white noise in step 1):
$$ J_k = n \cdot S(f_k) , \qquad n = 16384 . $$

### 5d. What the measured noise looks like

Compared with the white-noise guess of round 0 (same total noise, $7.4\times10^5$ at every $k$):

| frequency $k$ | 1 | 5 | 10 | 30 – 300 | 1000 | 3000 | 8192 (fastest) |
|---|---|---|---|---|---|---|---|
| measured $J_k$ / white guess | 23× | 13× | 11× | about 6× | 3× | 0.14× | 0.06× |

So the noise is far from white: **much more noise at low frequencies**, much less at high frequencies (the
fastest wiggles are probably removed by a filter in the readout electronics). The plot is in
**Method plots → "Amplitude spectra"** (noise used, compared with the template's spectrum).

**This is the point where the filter becomes "optimal".** In step 2, every frequency is weighted by
$|P_k|^2/J_k$, the pulse's power divided by the noise power at that frequency (plot: **"Signal-to-noise ratio per
frequency"**). With the measured $J_k$ the filter trusts each frequency exactly as much as its noise allows.

<details>
<summary>Which frequencies decide the amplitude (an important caveat)</summary>

Adding up $|P_k|^2/J_k$ from the lowest frequency upward, with the measured noise of this run:

| frequencies included | share of the total |
|---|---|
| $k = 1$ only | 64% |
| $k \le 4$ | 90% |
| $k \le 5$ | 95% |
| $k \le 12$ | 99% |

($P_k$ here is the template after the straight line of step 2a is removed, as the filter uses it.) The pulse is slow
and does not decay within the trace (step 4), so almost all of its power is in the slowest waves. That means **the
amplitude is decided mostly by $k = 1 \dots 5$, exactly the frequencies the pulse-free region cannot measure** (5c).
Their noise comes from the power-law extrapolation, so the result depends on that choice (`noise_lowf`).

One more imperfection: the noise is measured on the pulse-free region **without** the straight-line removal of step
2a, while the traces are filtered **with** it. The line removal changes the noise mainly at these same slowest
frequencies, which the noise spectrum does not know about.

**Does the guessed noise at $k \le 5$ bias the amplitudes? No; it only decides how good the filter is.** With
$E_k = A\,P_k + N_k$ the filter gives
$$ \hat A = A + \frac{1}{D}\sum_k w_k\,\mathrm{Re}\!\left[\frac{N_k P_k^*}{J_k}\right] , $$
and since the noise averages to zero, $\hat A$ averages to $A$ **for any** $J_k$. A wrong $J_k$ only gives some
frequencies the wrong weight, so the noise is averaged less well (a wider line), and the "expected FWHM" $2.355/\sqrt D$
is off. Test (2026-12-09): all traces re-filtered with the final template and the noise at $k \le 5$ changed:

| noise at $k \le 5$ | expected FWHM | amplitudes change (mean / rms) | T-corrected | T + gain drift |
|---|---|---|---|---|
| power law (default) | 16.2 eV | — | 42.1 eV | 35.0 eV |
| ×0.1 | 5.3 eV | −0.07 / 0.45 ADC | 43.8 eV | 36.1 eV |
| ×0.3 | 9.1 eV | −0.05 / 0.34 ADC | 43.6 eV | 35.8 eV |
| ×3 | 26.7 eV | +0.13 / 0.85 ADC | 41.5 eV | 35.6 eV |
| ×10 | 42.1 eV | +0.43 / 2.85 ADC | 45.1 eV | 41.6 eV |
| held constant (`noise_lowf = "const"`) | 12.7 eV | −0.05 / 0.41 ADC | 44.2 eV | 37.0 eV |
| ×100 | 64.3 eV | +1.11 / 7.33 ADC | 69.8 eV | 68.1 eV |

- **Bias:** the average amplitude moves by less than 0.5 ADC (40 ppm) even for a 10× wrong guess. It moves at all only
  because real pulses differ a little from the template (shape changes with temperature), so different weights
  average slightly different things. A common shift is absorbed by the 122 keV calibration anyway.
- **Resolution:** within a factor ~3 either way, the measured line width hardly changes (41.5 – 43.8 eV, errors
  ±0.8): the default is close to the best. Only a grossly wrong guess (×10, ×100) costs a lot.
- **What is not reliable** is the **expected FWHM** (step 6c): it swings from 5 to 42 eV with the guess. The
  16.2 eV "noise limit" should therefore be read as an estimate, not a measured number.
</details>

<details>
<summary>The other option: noise from the fit residuals (the original notebook)</summary>

With `noise_source = "residuals"`, the noise spectrum is instead the average power of what is left after the
fit, over all clean traces:
$$ J_k = \Big\langle\, \big|E_k - A_i\,P_k\,e^{-2\pi i\,k\tau_i/n}\big|^2 \Big\rangle_{i\,\in\,\text{clean}} . $$
This has the advantage of covering all frequencies of the full trace, with no extrapolation. But the residual is not
only noise: it also contains how each pulse's **shape** differs from the average template (the shape changes with
temperature, step 4). That difference sits at the low frequencies where the pulse is, up to 6× the real noise
below $k \approx 30$. The filter then distrusts exactly the frequencies that carry the pulse, and the result was
worse: about 66 eV instead of 46 eV (temperature-corrected FWHM). Therefore the default is now
`noise_source = "pretrigger"`, described above.
</details>

**End of step 5.** With the new template (step 4) and the new noise spectrum, the loop returns to **step 2**
for the next round.

<p class="muted small">In the code: <code>pretrigger_psd()</code> in <code>ampfit/methods/fleischmann.py</code>
(the residual version is <code>residual_psd()</code> inside <code>run()</code>).</p>

---

## Step 6 — The loop, and what the run keeps

### 6a. The loop at a glance

Steps 2 – 5 are repeated in rounds. Each round uses the template and noise spectrum built by the round before:

| round | step 2 fits with | step 3 | steps 4 – 5 build (for the next round) |
|---|---|---|---|
| 0 | median pulse, white noise (step 1) | 7278 clean | template and noise from those 7278 traces |
| 1 | the round-0 template and noise | 7418 clean, 152 changed | template and noise from those 7418 traces |
| 2 | the round-1 template and noise | 7420 clean, 4 changed → **stop** | — |

So the final amplitudes come from **round 2**, fitted with the template and noise spectrum built from round 1's
7418 clean traces.

### 6b. What is kept for every trace

From the last round, every one of the 9665 traces keeps:

- **amplitude** $A_i$ (ADC counts) — this is the number that goes into the spectrum;
- shift $\tau_i$, $\chi^2_i$, largest residual (step 2);
- the clean label and which of the six tests it failed (step 3).

The run also keeps the final template $p$, so the **Traces** tab can draw the fit of any trace:
$$ \text{fit}_i[j] = b_i + A_i\,p[j - \tau_i] . $$
(Small detail: the fit itself ignores a constant offset (step 2b) and, through the line removal of step 2a, also a
straight-line tilt across the whole trace. So if the trace's level or slope differs slightly from $b_i$ and the
template's, the drawn curve can sit a little above or below the trace, without that affecting $A_i$.)

### 6c. The expected resolution: what the noise alone would allow

The filter also tells how precise $A$ can be **if the only thing disturbing the pulses is the measured noise**
and every pulse really has the template's shape. The uncertainty of $A$ is then
$$ \sigma_A = \frac{1}{\sqrt{D}} , \qquad D = \sum_k w_k\,\frac{|P_k|^2}{J_k} $$
(the same $D$ as in step 2c), and the line width it would give is
$$ \Delta A_\text{FWHM} = 2.355\,\sigma_A = \frac{2.355}{\sqrt{D}} . $$

In this run: **1.72 ADC = 16.2 eV** at 122 keV (1 ADC = 9.41 eV). (With the cliff of step 2a kept it was
15.6 eV: the line removal takes a little pulse information away, see the box in 2a.) This is the **"Expected FWHM"** tile in the
Spectrum tab.

<details>
<summary>Where 1/√D comes from</summary>

$A$ is a weighted sum of the trace's frequency components (step 2c). Its noise is the same weighted sum of the
noise components $N_k$, which are independent with power $J_k$:
$$ A_\text{noise} = \frac{1}{D}\sum_k w_k\,\mathrm{Re}\!\left[\frac{N_k P_k^*}{J_k}\right]
\quad\Rightarrow\quad
\mathrm{Var}(A) = \frac{1}{D^2}\sum_k w_k\,\frac{|P_k|^2}{J_k^2}\,J_k = \frac{1}{D^2}\,D = \frac{1}{D} . $$
(Each $\mathrm{Re}[\ldots]$ term carries half of the power of $N_k P_k^*/J_k$; the weights $w_k$ that count every
frequency twice make up the other half.) A large $D$, i.e. much pulse power where the noise is small, means a
precise amplitude.
</details>

**How this compares with what is measured:**

| | FWHM at 122 keV |
|---|---|
| expected from the noise alone | 16.2 eV |
| measured, raw amplitudes (all 9665 traces) | 222 eV |
| measured, after the drift correction | 198 eV |
| measured, after the temperature correction (2813 traces with a temperature reading) | 42.2 eV |

The raw line is 14× wider than the noise allows, mostly because the detector's response changes with temperature
(step 7). Even after the temperature correction it is still 2.6× wider: something besides the noise (the
temperature reading's own error, pulse-shape changes) still spreads the amplitudes. See the **Notes & log** tab.

### 6d. The plots this run makes

In **Method plots**:

- **Template (Musterpuls)** — the final template $p$, times its peak (step 4);
- **Amplitude spectra** — $\sqrt{J_k}$ of the noise used (step 5), the other noise estimate (from the fit
  residuals, dotted, for comparison) and the template's spectrum $|P_k|$;
- **Signal-to-noise ratio per frequency** — $|P_k|^2/J_k$: how much each frequency counts;
- **Optimal filter in the time domain** — the function $g$ that the trace is convolved with in step 2c.

**End of step 6.** The method itself is done. The amplitudes then go through the steps that every method shares:
step 7.

<p class="muted small">In the code: the loop and the end of <code>run()</code> in
<code>ampfit/methods/fleischmann.py</code> (<code>run.set_columns</code>, <code>run.set_model</code>,
<code>run.add_stats</code>, <code>run.add_figure</code>).</p>

---

## Step 7 — After the method: corrections, energy scale and FWHM

It takes the 9665 amplitudes $A_i$ and makes the versions you can choose with the **Raw / Drift-corrected /
Temperature-corrected / T + gain drift** buttons, then measures the width of the 122 keV line for each.

The drift and temperature corrections (7a, 7b) are the same for every method; they are **two separate
alternatives**, both applied to the raw amplitudes. The **gain-drift correction** (7c, from Katherina von Schoeler's
thesis) comes **after** the temperature correction. All are fitted on the **clean** traces of step 3 only, and then
applied to **all** traces.

### 7a. Drift correction: a slow change over the run

Assume the detector's response changes slowly and steadily during the measurement. Then the amplitude grows (or
shrinks) linearly with the trace number $e_i$ (0 … 9664, in the order recorded). Fit a straight line to the clean
traces,
$$ A_i \approx c_0 + c_1\, e_i , $$
and divide every amplitude by the line, scaled to 1 at the clean traces' average trace number $\bar e$:
$$ A_i^\text{drift} = A_i \Big/ \frac{c_0 + c_1 e_i}{c_0 + c_1 \bar e} . $$

In this run $c_1 = 0.0011$ ADC per trace: a change of only **0.08%** (11 ADC) from the first to the last trace.
The FWHM goes from 222 to 198 eV, so a steady drift is not the main problem.

### 7b. Temperature correction

The pulse height of this detector depends on its temperature. The data file has a temperature reading **T4** for
each trace (in the units stored in the file). Look at **Diagnostics → "Raw amplitude vs. temperature reading T4"**:
the amplitudes lie on a clear falling line (correlation −0.91 for the clean traces).

**Which T4 readings can be used.** Not all of them are real, fresh readings. A reading is used only if:

| condition | traces left |
|---|---|
| the reading has a valid uncertainty, and is not the placeholder value 44 | 8352 |
| it is within ±25% of the median reading | 8350 |
| it is **fresh**: the age of the reading (T4dt) is at most $10^9$ (the file's time units) | **2813** |

The freshness test removes most traces: 4230 of them carry the same old value 41170, repeated long after it was
read. Traces without a usable reading get **no** temperature-corrected amplitude, so the temperature-corrected
spectrum has only 2813 traces.

**The fit.** On the traces that are both clean and have a usable reading (2397 here), fit a straight line of
amplitude against temperature:
$$ A_i \approx a + b\,(T_i - T_\text{ref}) , $$
where $T_\text{ref}$ = 43421.4 is the median of all usable readings (the same for every run, so different methods
are corrected to the same temperature). Then move every amplitude to what it would have been at $T_\text{ref}$:
$$ A_i^\text{temp} = A_i \cdot \frac{a}{a + b\,(T_i - T_\text{ref})} . $$

In this run: $a$ = 12 967.0 ADC, $b = -0.00775$ ADC per T4 unit. Over the range of usable readings
(34 300 – 45 900, 1%–99%), the amplitude changes by about **90 ADC** from one end to the other, much more than the line width the noise
allows (1.72 ADC). After the correction the scatter of the clean traces around the line is 2.0 ADC (robust σ).

<details>
<summary>Why a "robust" line fit (Tukey biweight)</summary>

An ordinary least-squares line is pulled by a few far-away points: about 2% of the clean traces lie 20 – 80 ADC
below the trend, and a few T4 readings jump far above their neighbours. They tilted the ordinary fit enough to
leave a visible trend after the correction.

The robust fit is done in rounds. After each round, every point gets a weight from its distance $r$ to the line,
measured in units of the robust spread $s$ of all distances (median-based, as in step 3):
$$ u = \frac{r}{4.685\,s}, \qquad
\text{weight} = \begin{cases} (1 - u^2)^2 & |u| < 1 \\ 0 & \text{otherwise} \end{cases} $$
Points near the line count fully, points further out count less, and points beyond $4.685\,s$ do not count at all.
The line is refitted with these weights, until it stops changing. Here 82 of the 2397 points end with weight 0. The
weights are shown in **Diagnostics** (fit and residuals).
</details>

### 7c. Gain-drift correction (K. von Schoeler's thesis, ch. 3.5)

Even after the temperature correction, the amplitude still wanders up and down by a few ADC over minutes (see
**Diagnostics → "Temperature-corrected amplitude vs. trigger time"**). The thesis removes such slow changes of the
gain with the calibration line itself.

**The correction.** The time is cut into intervals of length $\Delta t$. In each interval, the mean temperature-corrected
amplitude of the **calibration events** (clean, with a temperature correction, within ±4 robust σ of the line:
2297 events) is computed, and every amplitude in the interval is scaled so that this mean equals the mean over the
whole time (thesis eq. 3.9):
$$ \tilde A_i = A_i^\text{temp}\;\frac{\langle A^\text{temp}\rangle_\text{all}}{\langle A^\text{temp}\rangle_{\Delta t\ \ni\ t_i}} . $$

**Choosing $\Delta t$.** Short intervals follow faster changes but have fewer events, so their mean is noisier. As in
the thesis (appendix A.6), the resolution is computed for $\Delta t$ = 30 s … 3000 s and fitted with
$R(\Delta t) = a_2/\Delta t + a_1\,\Delta t + a_0$, whose minimum is used (**Method plots → "Gain drift: averaging
interval scan"**). Here the resolution keeps improving down to the shortest interval (the fit has no minimum,
$a_2 < 0$), so the shortest one is taken: **30 s**, about 13 calibration events per interval.

**Result: 35.0 ± 0.7 eV** (from 42.2 eV). See **Method plots → "Corrected amplitude vs. time"** for before/after.

<details>
<summary>How much of this is real? A cross-check</summary>

Here the same line both sets the correction and is measured (the thesis uses two different lines). That makes the
result look better than it is, most of all with short intervals: an event in an interval of 13 pulls that
interval's mean towards itself.

Check: the interval means are computed from the even-numbered events only and the line width is measured on the
odd-numbered ones, and the other way round (average of both):

| interval | same events (stored) | measured on the other half |
|---|---|---|
| no correction | 42.2 eV | 41.6 eV |
| 30 s | 35.0 eV | **37.5 eV** |
| 60 s | 36.2 eV | 37.9 eV |
| 120 s | 37.7 eV | 38.8 eV |
| 300 s | 39.9 eV | 39.9 eV |

So the real gain is about **4 eV** (41.6 → 37.5 eV); the stored 35.0 eV is about 2 eV too optimistic. The same check
for katherina (thesis corrections): 53.1 → 39.4 eV. With the gain-drift correction, fleischmann remains better.
</details>

The parameter `gain_drift = "none"` switches this step off; `drift_dt_s` fixes the interval instead of scanning it.

### 7d. The line width (FWHM) and the energy scale

For each version (raw, drift-, temperature-corrected, T + gain drift), the amplitudes are put into a histogram and a Gaussian is
fitted to the peak:

1. **Bin width**: chosen automatically between 0.25 and 8 ADC with the Shimazaki–Shinomoto rule (box below).
   Here 2.25 ADC for raw, 2.5 ADC for drift-corrected, 0.25 ADC for temperature-corrected and T + gain drift.
2. **Fit**: a Gaussian with height, centre $\mu$ and width $\sigma$. Each bin is compared with the Gaussian
   **integrated over that bin** (not just its value at the bin centre), so the result does not depend on the bin
   width. Each bin's error is $\sqrt{\text{counts}}$ (Poisson).
3. **Only the peak**: just the bins within $\mu \pm 2.5\,\sigma$ are fitted. Since $\mu$ and $\sigma$ are not known
   in advance, this is repeated 3 times, re-centring the window on the last fit.
4. $\text{FWHM} = 2\sqrt{2\ln 2}\;\sigma = 2.3548\,\sigma$.

**Energy scale.** The line is known to be at 122 keV, so the fitted centre $\mu$ fixes the scale (one point, through
zero):
$$ E = A \cdot \frac{122\ \text{keV}}{\mu} , \qquad \text{FWHM}_\text{eV} = \text{FWHM}_\text{ADC}\cdot\frac{122\,000}{\mu} . $$
Each version is calibrated with its own $\mu$ (about 9.41 eV per ADC).

**Result of the current run:**

| version | traces | $\sigma$ (ADC) | FWHM (ADC) | FWHM at 122 keV | fit $\chi^2$/ndf |
|---|---|---|---|---|---|
| raw | 9665 | 10.04 | 23.7 ± 0.2 | 222 eV | 8.4 |
| drift-corrected | 9665 | 8.93 | 21.0 ± 0.2 | 198 eV | 7.3 |
| temperature-corrected | 2813 | 1.90 | 4.49 ± 0.09 | **42.2 ± 0.8 eV** | 1.5 |
| T + gain drift (7c) | 2813 | 1.58 | 3.72 ± 0.08 | **35.0 ± 0.7 eV** (cross-checked: ~37.5) | 1.8 |

(The run "fleischmann" of 30.11, which still had the cliff of step 2a, gave 45.6 ± 0.9 eV here.)

The large $\chi^2$/ndf of the raw and drift-corrected fits says that their peaks are not Gaussian (they are a mix of
traces at different temperatures). After the temperature correction the peak is close to a Gaussian.

The **Spectrum** tab redoes this same fit live, so the controls at the top (Bin, auto, Fit ±, units) change it
directly; the stored numbers above use the defaults.

<details>
<summary>How the automatic bin width is chosen</summary>

Too-wide bins blur the line; too-narrow bins make every bin count noisy. The Shimazaki–Shinomoto rule estimates,
for each candidate bin width $\Delta$, how far the histogram is from the true distribution on average, using only
the counts $k$ of the bins (over the line region, median ± 6 robust σ):
$$ \text{cost}(\Delta) = \frac{2\,\overline{k} - \mathrm{var}(k)}{\Delta^2} , $$
and takes the $\Delta$ with the lowest cost, from 0.25 to 8 ADC in steps of 0.25. Because the Gaussian is
integrated over the bins, the FWHM barely changes with $\Delta$ anyway; the rule mainly gives a histogram that
looks right.
</details>

**End of step 7 — and of the method.** These are the numbers in the run list on the left and in the Spectrum tab
tiles.

<p class="muted small">In the code: <code>Run.finalize()</code> in <code>ampfit/results.py</code> calls
<code>drift_correct</code>, <code>temperature_correct</code> (with <code>temperature_valid</code> and
<code>robust_linear_fit</code>), <code>thesis.gain_drift</code> (<code>ampfit/thesis.py</code>) and <code>fwhm_of</code> → <code>optimal_bin_width</code>,
<code>gaussian_fit_fwhm</code>, all in <code>ampfit/common.py</code>.</p>
