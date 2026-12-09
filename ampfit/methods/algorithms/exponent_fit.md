# Exponent fit (free fit of every trace)

Port of `exponent_fit_method.ipynb`. Code: `ampfit/methods/exponent_fit.py`. Slow (≈ 1 s per trace per thread).

**Idea.** Describe every pulse by an analytic function and fit all its parameters freely, trace by trace.

### 1. Pulse model
$$
f(t) = c + \Theta(t - t_0)\,A_0\Big[e^{-\left((t-t_0)/\tau_1\right)^{\beta}} - e^{-(t-t_0)/\tau_r}\Big]
$$
six parameters: start time $t_0$, scale $A_0$, rise time $\tau_r$, decay time $\tau_1$, stretching exponent $\beta$
(a stretched exponential decay; $\beta = 1$ is a plain exponential), baseline $c$. $\Theta$ is the step function.

### 2. Starting values from the median pulse
From the median pulse $r[j]$ (median of all baseline-subtracted traces), with peak value $H$ at sample $k_\text{max}$:
- onset $t_\text{on}$ = first sample with $r > 0.02\,H$; time to peak $t_p = k_\text{max} - t_\text{on}$;
- $\tau_1$: straight-line fit of $\ln r[j]$ on the tail ($j \ge k_\text{max} + 2t_p$), $\tau_1 = -1/\text{slope}$;
- $\tau_r$: the root of the peak-time condition of a double exponential,
  $$ t_p = \frac{\tau_r\,\tau_1}{\tau_1 - \tau_r}\,\ln\frac{\tau_1}{\tau_r} ; $$
- $A_0 = H \big/ \big(e^{-t_p/\tau_1} - e^{-t_p/\tau_r}\big)$, $\beta = 1$, $c = 0$.

The model is then fitted to the median pulse; its parameters $\hat p_\text{med}$ start every trace fit.

### 3. Fit of every trace
Unweighted least squares (scipy `curve_fit`, trust-region reflective, all six parameters free):
$$ \hat p_i = \arg\min_p \sum_{j} \big(s_i[j] - f(j;\,p)\big)^2 , $$
start $\hat p_\text{med}$ with $c = b_i$, bounds $t_0 \in t_\text{on} \pm$ `t0_window`, $A_0 \ge 0$, $1 \le \tau_r \le 10^5$,
$1 \le \tau_1 \le 10^6$, $0.3 \le \beta \le 3$.

### 4. Amplitude
The height of the fitted function above its baseline, on the sample grid:
$$ A_i = \max_j f(j;\,\hat p_i) - \hat c_i . $$
Clean = the fit converged. $\chi^2_i = \sum_j (s_i[j]-f)^2/\sigma_i^2$, ndf $= n - 6$.

### Notes
- The model does not describe the real pulse exactly near its top: the fitted function's peak sits ≈ 26 ADC counts
  (0.2%) below that of the fixed-shape fits. This is a constant scale difference (removed by the energy calibration),
  not extra scatter.
- $\beta$ and $\tau_1$ trade off against each other (plot *beta_vs_tau1*), so individual parameters are poorly
  determined even when the amplitude is good.

### Parameters
`t0_window` (allowed range of $t_0$ around the onset, samples) · `n_threads` (speed only).
