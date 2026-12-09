# Exponent fit 2 (fixed pulse shape, 3 parameters per trace)

Port of `exponent_fit_method_2.ipynb`. Code: `ampfit/methods/exponent_fit_2.py` and `_shape.py`.

**Idea.** All pulses have the same shape. Determine that shape once (as an analytic function, from the average of
the good traces), then fit each trace with only its height, its baseline and its arrival time free.

### 1. Pulse shape
With `shape_model = "full"` (default), for $\Delta = t - t_0 \ge 0$:
$$
g(\Delta) = -e^{-\Delta/\tau_r} + a_1\,e^{-\Delta/\tau_1} + (1-a_1)\,e^{-(\Delta/\tau_2)^{\beta}}, \qquad g(0) = 0,
$$
a rise ($\tau_r$) and a decay made of a plain and a stretched exponential. (`"stretched"`:
$g = e^{-(\Delta/\tau_1)^\beta} - e^{-\Delta/\tau_r}$.) The shape is scaled to **unit peak**,
$$ S(\Delta) = \frac{g(\Delta)}{\max_{\Delta'} g(\Delta')}\quad(\Delta > 0), \qquad S = 0 \ (\Delta \le 0), $$
(maximum searched on a 0.05-sample grid), so the fitted scale is directly the pulse height in ADC counts.

### 2. Round 0: shape from the median pulse
Starting values as in *exponent_fit* (onset, tail slope, peak-time condition); first the stretched model, then the
full model is fitted to the median pulse: $\hat t_0$ and the shape parameters $\theta = (\tau_r, a_1, \tau_1, \tau_2, \beta)$.

### 3. Fit of every trace
$$ x_i[j] \approx c_i + A_i\, S\big(j - \hat t_0 - s_i\big), \qquad x_i = s_i - b_i . $$
For each integer shift $s \in [-50, 50]$ (`max_shift`) $A$ and $c$ follow in closed form (linear least squares,
as in Katherina's method):
$$ A = \frac{n\,S_{ty} - S_t S_y}{n\,S_{tt} - S_t^2}, \qquad c = \frac{S_y - A\,S_t}{n}, \qquad \mathrm{RSS}(s) = \sum_j x^2 - A\,S_{ty} - c\,S_y . $$
Around the best integer shift a parabola through $\mathrm{RSS}(s_0-1), \mathrm{RSS}(s_0), \mathrm{RSS}(s_0+1)$ gives the
sub-sample shift
$$ \delta = \frac{r_- - r_+}{2\,(r_- - 2r_0 + r_+)} \in [-1, 1], \qquad s_i = s_0 + \delta , $$
and $A_i$, $c_i$ are recomputed with the shape evaluated at $s_i$ (the analytic shape can be shifted by any amount).
$\chi^2_i = \mathrm{RSS}_i/\sigma_i^2$, ndf $= n - 3$.

### 4. Clean selection and shape update (iterated)
1. Flag outliers with robust z-scores (see *Clean selection* below) → clean set.
2. Align the clean traces on their fitted shift and average them:
   $\displaystyle \bar x[j] = \frac{1}{N_\text{clean}}\sum_{i\in\text{clean}} \big(s_i[j + s_i] - c_i - b_i\big)$ (linear interpolation).
3. Refit $\hat t_0$ and $\theta$ to $\bar x$ (`curve_fit`).
4. Repeat from step 3 of the fit until fewer than 0.2% of the traces change status (`stable_fraction`), at most
   `n_iter_max` rounds.

### 5. Output
$A_i$ (ADC counts, height of the unit-peak shape above $c_i$), $c_i$, $s_i$, $\chi^2_i$. The template drawn in the
Traces tab is the final shape.

### Why it does well
The fit uses every sample of the pulse with equal weight (a white-noise matched filter) and the shape comes from the
average of thousands of traces, so it has almost no noise of its own. Its weakness: equal weights are not optimal for
the red (low-frequency) noise here; the optimal filter with the right noise spectrum reaches the same resolution.

### Parameters
`shape_model` (`full` / `stretched`) · `max_shift` · `z_cut` · `n_iter_max`, `stable_fraction` · `t0_window` (range of $t_0$ in the shape fit).
