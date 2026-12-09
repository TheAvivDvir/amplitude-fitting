# Optimal filter (Fleischmann)

A. Fleischmann, dissertation (2003), sections 5.2.2 and 7.3.2. Code: `ampfit/methods/fleischmann.py`.

**Idea.** Every pulse has the same shape, only its height $A$ and arrival time differ. The best estimate of $A$
weights each frequency by how much signal it carries compared with the noise there: frequencies where the
pulse is strong and the noise weak count most.

### 1. Model of a trace
After subtracting the baseline, $x_i[j] = s_i[j] - b_i$, a trace is modelled as
$$ x[j] = A\, p[j - \tau] + n[j], $$
where $p$ is the **template** (the average pulse, scaled to peak 1), $\tau$ the arrival-time shift and $n$ the noise.

### 2. Into the frequency domain
With the discrete Fourier transform (DFT)
$$ E_k = \sum_{j=0}^{n-1} x[j]\, e^{-2\pi i jk/n}, \qquad P_k = \sum_{j=0}^{n-1} p[j]\, e^{-2\pi i jk/n}, $$
a time shift becomes a phase factor, $p[j-\tau] \;\to\; P_k\, e^{-2\pi i k\tau/n}$. Stationary noise has
independent Fourier components with variance
$$ J_k = \big\langle |N_k|^2 \big\rangle \qquad \text{(the noise power spectrum, step 6).} $$

### 3. Least squares with the noise spectrum as weights
$$
\chi^2(A,\tau) = \sum_{k} w_k\,\frac{\big|E_k - A\,P_k\,e^{-2\pi i k\tau/n}\big|^2}{J_k},
\qquad w_0 = 0,\;\; w_k = 2\ (0<k<\tfrac n2),\;\; w_{n/2} = 1 .
$$
The weights $w_k$ count the negative frequencies (they mirror the positive ones for a real trace);
$k = 0$ (the constant offset) is left out, so an unknown baseline offset cannot bias $A$.

### 4. The best amplitude for every shift: the filtered signal
Setting $\partial\chi^2/\partial A = 0$ at fixed $\tau$:
$$
A(\tau) = \frac{\displaystyle\sum_k w_k\,\operatorname{Re}\!\left[\frac{E_k\, P_k^{*}}{J_k}\, e^{2\pi i k\tau/n}\right]}
{\displaystyle\sum_k w_k\,\frac{|P_k|^2}{J_k}} .
$$
As a function of $\tau$ this is an inverse DFT, i.e. the trace convolved with the **optimal filter**
$$ \tilde g_k = \Big(\sum_{k'} w_{k'}\frac{|P_{k'}|^2}{J_{k'}}\Big)^{-1} \frac{P_k^{*}}{J_k}, $$
computed for all $\tau$ at once with one FFT per trace. Since
$\chi^2_\text{min}(\tau) = \text{const} - A(\tau)^2 \sum_k w_k |P_k|^2/J_k$, the best shift is where $A(\tau)$ is
**largest**.

### 5. Amplitude and arrival time
$A(\tau)$ is evaluated at integer shifts $\tau \in [-50, 50]$ (`max_shift`). Around the largest value $y_0$ (neighbours
$y_\pm$) a parabola gives the sub-sample shift and the peak value:
$$
\delta = \frac{y_- - y_+}{2\,(y_- - 2y_0 + y_+)}\in[-1,1], \qquad
A = y_0 - \frac{(y_+ - y_-)^2}{8\,(y_- - 2y_0 + y_+)}, \qquad \tau = \tau_0 + \delta .
$$
$A$ is in ADC counts because $p$ has peak 1. The run also stores $\chi^2(A,\tau)$ of step 3 and the largest
time-domain residual $\max_j\big(x[j] - A\,p[j-\tau]\big)$ (for the pile-up flag).

### 6. The noise spectrum $J_k$
Fleischmann measures $J_k$ on pulse-free traces of the same length. Here every trace contains a pulse, but its
first $L = L_b = 3274$ samples do not. For every clean trace $i$:

1. take $x_i[j]$, $j < L$, minus its mean;
2. multiply by a Hann window $h_j = \sin^2(\pi j / L)$ (reduces leakage of the strong low-frequency noise into higher frequencies);
3. average the power over traces and normalise to a power spectral density per sample:
$$ S(f_m) = \frac{\big\langle\,\big|\sum_{j<L} h_j\,x_i[j]\,e^{-2\pi i jm/L}\big|^2\big\rangle_i}{\sum_j h_j^2}, \qquad f_m = \frac mL . $$
For white noise of variance $\sigma^2$, $S = \sigma^2$.
4. For stationary noise, a DFT of length $n$ has $J_k = n\, S(k/n)$. $S$ is interpolated linearly in $\log S$ vs.
$\log f$. Below $f = 1/L$ (bins $k < n/L \approx 5$) the short window has no information: $S$ is continued with a
power law $S \propto f^{\alpha}$ fitted to the lowest 7 measured points (`noise_lowf = "powerlaw"`, $\alpha\approx-0.36$),
or held at the lowest value (`"const"`).

The notebook instead used the fit residuals, $J_k = \langle |E_k - A P_k e^{-2\pi i k\tau/n}|^2\rangle$
(`noise_source = "residuals"`). Those contain the trace-to-trace pulse-shape variation (it changes with temperature),
up to $6\times$ the real noise below $k\approx 30$, where most of the pulse power is. That under-weights the best
frequencies: 66 eV instead of 46 eV.

### 7. Template and iteration
- **Round 0:** $p$ = median of all baseline-subtracted traces, scaled to peak 1; white noise $J_k = n\,\operatorname{med}(\sigma_i)^2$.
- Filter all traces (steps 4–5), select the clean traces (robust z-scores, see *Clean selection* below), then rebuild:
  $$ p[j] = \frac{\bar x[j] - \overline{\bar x}_{j<L_b}}{\max_j(\cdot)}, \qquad \bar x[j] = \frac{1}{N_\text{clean}}\sum_{i\,\in\,\text{clean}} x_i[j + \tau_i] , $$
  i.e. the clean traces aligned by their fitted shift (linear interpolation, no wrap-around) and averaged; and $J_k$ from step 6.
- Repeat until fewer than 0.2% of the traces change clean status (at most `n_iter_max` = 4 rounds).

### 8. Expected resolution
For Gaussian stationary noise the amplitude error is $\sigma_A = \big(\sum_k w_k |P_k|^2/J_k\big)^{-1/2}$
(eqs. 5.22–5.27), so
$$ \Delta A_\text{FWHM} = \frac{2.355}{\sqrt{\sum_k w_k\,|P_k|^2/J_k}} \qquad\text{(ADC; in eV: }\times 122\ \text{keV}/\mu\text{)} . $$
This is the "Expected FWHM" tile (≈15.5 eV). The measured ≈46 eV is limited by the temperature knowledge, not by
this noise (see the findings in the Notes tab).

### Parameters
`max_shift` (shift scan ±, samples) · `z_cut` (clean selection) · `n_iter_max`, `stable_fraction` (iteration) ·
`noise_source` (`pretrigger` / `residuals`) · `noise_lowf` (`powerlaw` / `const`) · `chunk` (traces per FFT batch, speed only).
