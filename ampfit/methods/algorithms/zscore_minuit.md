# Z-score + MINUIT (free 8-parameter fit of every trace)

Port of `zscore_minuit_method.ipynb`. Code: `ampfit/methods/zscore_minuit.py`. Slow (≈ 1 h on all traces).

**Idea.** Select the good traces exactly as *exponent_fit_2* does, then fit every trace with the full pulse model with
**all** its parameters free, so each trace may have its own shape.

### 1. Clean selection
Identical to *exponent_fit_2* steps 1–4 with the full shape: fixed-shape fit $x_i \approx c_i + A_i\,S(j - \hat t_0 - s_i)$,
robust z-score flags, shape rebuilt from the aligned clean traces, iterated until stable. This gives the clean set, the
final shape parameters $\hat\theta$ and per-trace starting values $(A_i, c_i, s_i)$.

### 2. Model
$$
f(t) = c + A_0\, g\big(t - t_0\big), \qquad
g(\Delta) = -e^{-\Delta/\tau_r} + a_1\,e^{-\Delta/\tau_1} + (1-a_1)\,e^{-(\Delta/\tau_2)^{\beta}} \ (\Delta\ge 0),\quad g = 0\ (\Delta<0),
$$
8 free parameters $(t_0, A_0, c, \tau_r, a_1, \tau_1, \tau_2, \beta)$.

### 3. Fit of every trace (MINUIT)
$$ \hat p_i = \arg\min_p\; \chi^2_i(p) = \sum_{j} \left(\frac{s_i[j] - f(j;\,p)}{\sigma_i}\right)^2 $$
with MIGRAD (run a second time if the first is not valid). Start: $t_0 = \hat t_0 + s_i$,
$A_0 = A_i / \max_\Delta g(\Delta;\hat\theta)$, $c = c_i$, shape $= \hat\theta$. Limits: $t_0$ within ± `t0_window` of its
start, $A_0 \ge 0$, $1 \le \tau_r \le 10^5$, $0 \le a_1 \le 1$, $1 \le \tau_{1,2} \le 10^6$, $0.3 \le \beta \le 3$.

### 4. Amplitude
The height of the fitted pulse above its baseline,
$$ A_i = \hat A_0\,\max_{\Delta} g(\Delta;\,\hat\theta_i) , $$
the maximum found on the integer grid and refined with a bounded 1-D minimisation around it.
$\chi^2_i$ from MINUIT, ndf $= n - 8$. Clean = the selection of step 1 (MINUIT validity is an extra flag).

### Notes
With the shape free per trace, the fit can absorb real shape changes (e.g. with temperature), but each trace's shape
is then estimated from its own noisy samples. In practice it gives the same resolution as *exponent_fit_2*, at a
hundred times the run time.

### Parameters
`max_shift`, `z_cut`, `n_iter_max`, `stable_fraction` (step 1) · `t0_window` · `n_threads` (speed only).
