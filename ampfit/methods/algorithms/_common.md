## Steps shared by all methods

### Notation
Trace $i$ ($i = 1,\dots,N$, $N = 9665$) has samples $s_i[j]$, $j = 0,\dots,n-1$, $n = 16384$. The trigger is at
sample 4094. The pulse already starts to rise slightly before the trigger, so the **baseline window** is the first
80% of the pre-trigger region, $j < L_b = 3274$.

### Baseline quantities (computed once, used by every method)
$$
b_i = \frac{1}{L_b}\sum_{j<L_b} s_i[j], \qquad
\sigma_i^2 = \frac{1}{L_b}\sum_{j<L_b}\big(s_i[j]-b_i\big)^2, \qquad
m_i = \frac{\sum_{j<L_b}(j-\bar j)\,s_i[j]}{\sum_{j<L_b}(j-\bar j)^2}
$$
$b_i$ is the baseline level, $\sigma_i$ the baseline noise (used as the per-sample error in the $\chi^2$ of the fits)
and $m_i$ the baseline slope (large when the tail of an earlier pulse is still decaying).

### Clean selection (fleischmann, exponent_fit_2, zscore_minuit)
Outliers are found with the **robust z-score**, which uses the median and the median absolute deviation (MAD)
instead of mean and standard deviation, so the outliers themselves do not inflate the scale:
$$
z(x_i) = \frac{x_i - \operatorname{med}(x)}{1.4826\,\operatorname{MAD}(x)}, \qquad
\operatorname{MAD}(x) = \operatorname{med}\big|x - \operatorname{med}(x)\big| .
$$
(For a Gaussian, $1.4826\,\mathrm{MAD} = \sigma$.) A trace is **not clean** if any of these holds ($z_\text{cut} = 5$):

| flag | condition |
|---|---|
| noisy baseline | $z(\sigma_i) > z_\text{cut}$ |
| sloped baseline | $\lvert z(m_i)\rvert > z_\text{cut}$ |
| pile-up | $z(\max_j r_i[j]) > z_\text{cut}$, $r_i$ = fit residual (a second pulse leaves a large positive residual) |
| $\chi^2$ outlier | $z(\chi^2_i) > z_\text{cut}$ |
| amplitude outlier | $\lvert z(A_i)\rvert > z_\text{cut}$ |
| shift at edge | $\lvert s_i\rvert \ge s_\text{max}-1$ (the time-shift scan did not find a minimum inside its range) |

The clean set is used **only inside the methods** (to build templates, noise spectra and to fit the corrections).
Every spectrum and FWHM in the dashboard uses **all** traces.

### Drift correction (linear in event number)
Fitted on clean traces: $A_i \approx \alpha + \beta\, i$. Corrected amplitude
$A_i^\text{drift} = A_i \,\dfrac{\alpha + \beta\,\bar i_\text{clean}}{\alpha + \beta\, i}$.

### Temperature correction
The gain of a magnetic calorimeter depends on its temperature. Usable readings: $T_4 \ne 44$, finite uncertainty,
within 25% of the median reading, and fresh (age $\le 10^9$). Only 2813 traces have one; the others get no
temperature-corrected value.

A straight line is fitted to the clean traces with a usable reading,
$$ A_i = a + b\,(T_i - T_\text{ref}), \qquad T_\text{ref} = \operatorname{med}(T_4 \text{ of all usable readings}), $$
the same $T_\text{ref}$ for every run. The fit is **robust (Tukey biweight)**: iteratively reweighted least squares,
$$
(a,b) = \arg\min \sum_i w_i\, r_i^2,\quad r_i = A_i - a - b(T_i-T_\text{ref}),\quad
w_i = \begin{cases}(1-u_i^2)^2 & |u_i|<1\\ 0 & \text{otherwise}\end{cases},\quad
u_i = \frac{r_i}{4.685\cdot 1.4826\,\operatorname{MAD}(r)} ,
$$
repeated until $(a,b)$ no longer change. Traces far from the line (pile-up, glitchy readings) get weight 0.
Every amplitude is then moved to $T_\text{ref}$:
$$ A_i^{T} = A_i\,\frac{a}{a + b\,(T_i - T_\text{ref})} . $$

### Energy resolution (FWHM)
**Bin width.** Shimazaki–Shinomoto rule: for the line region ($\operatorname{med} \pm 6$ robust $\sigma$), choose the
width $\Delta \in \{0.25, 0.5, \dots, 8\}$ ADC that minimises
$$ C(\Delta) = \frac{2\bar k - v_k}{\Delta^2}, $$
with $\bar k$ and $v_k$ the mean and variance of the bin counts $k_m$. This is the "auto" bin in the top bar.

**Bin-integrated Gaussian fit.** The expected count in bin $m$ (edges $x_m$, $x_m+\Delta$) is the Gaussian integrated over the bin,
$$
\mu_m(A,\mu,\sigma) = \frac{A}{\Delta}\int_{x_m}^{x_m+\Delta} e^{-\frac{(x-\mu)^2}{2\sigma^2}}\,dx
= \frac{A\,\sigma}{\Delta}\sqrt{\frac{\pi}{2}}\left[\operatorname{erf}\frac{x_m+\Delta-\mu}{\sqrt2\,\sigma} - \operatorname{erf}\frac{x_m-\mu}{\sqrt2\,\sigma}\right],
$$
and $(A,\mu,\sigma)$ minimise
$$ \chi^2 = \sum_{m:\ |c_m-\mu| \le 2.5\sigma} \frac{(k_m - \mu_m)^2}{\max(k_m, 1)} $$
over the bins whose centre $c_m$ lies within $\mu \pm 2.5\sigma$ (window re-centred 3 times). Because the model is
integrated over each bin, the fitted $\sigma$ does not depend on the bin width.
$$ \mathrm{FWHM} = 2\sqrt{2\ln 2}\;\sigma \approx 2.3548\,\sigma . $$

**Energy calibration** (one point, through zero): the fitted line position $\mu$ is the 122 keV line,
$$ E_i = A_i\,\frac{122\ \text{keV}}{\mu}, \qquad \Delta E_\text{FWHM} = \mathrm{FWHM}\cdot\frac{122\ \text{keV}}{\mu} . $$
