# Katherina's method (template fit with a χ² pre-selection)

Port of `katherina_method.ipynb`. Code: `ampfit/methods/katherina.py`.

**Idea.** Build an average pulse (template) from the traces that look like a typical pulse, then fit every trace
with that template, scaled, shifted in time and offset.

### 1. Reference: the median trace
For every sample, the median over all baseline-subtracted traces,
$$ r[j] = \operatorname*{med}_i\big(s_i[j] - b_i\big), \qquad \sigma_r = \operatorname{std}\big(r[j]\big)_{j<L_b} . $$

### 2. How well each trace matches the median trace
With $x_i[j] = s_i[j] - b_i$, the best scale factor and the residual sum of squares are
$$ a_i = \frac{\sum_j x_i[j]\,r[j]}{\sum_j r[j]^2}, \qquad \mathrm{RSS}_i = \sum_j \big(x_i[j] - a_i\, r[j]\big)^2 , $$
and the reduced $\chi^2$, counting the noise of the trace and of the (scaled) reference,
$$ \chi^2_{\text{red},i} = \frac{\mathrm{RSS}_i}{\big(\sigma_i^2 + a_i^2\,\sigma_r^2\big)\,(n-1)} . $$

### 3. Template
Traces with $\chi^2_{\text{red},i} \le \chi^2_\text{thr}$ (`chi2_threshold` = 1.05) are **clean**. Their average is the template,
$$ \tau[j] = \frac{1}{N_\text{pass}}\sum_{i\,\in\,\text{pass}} x_i[j], $$
with height $H = \tau[j^*] - \bar\tau_{j<L_b}$, $j^* = \arg\max_j|\tau[j] - \bar\tau_{j<L_b}|$.
(No alignment: the traces are averaged as recorded.)

### 4. Fit of every trace
$$ s_i[j] \approx c_i + a_i\,\tau[j - k], \qquad k \in \{-50,\dots,50\}\ (\texttt{max\_shift}), $$
the shifted template padded with its edge values. For each integer shift $k$ the linear least-squares solution is
closed-form ($S_t = \sum_j \tau_k[j]$, $S_{tt} = \sum_j \tau_k[j]^2$, $S_y = \sum_j s_i[j]$, $S_{ty} = \sum_j \tau_k[j]\,s_i[j]$):
$$ a = \frac{n\,S_{ty} - S_t S_y}{n\,S_{tt} - S_t^2}, \qquad c = \frac{S_y - a\,S_t}{n}, \qquad \mathrm{RSS} = \sum_j s_i[j]^2 - a\,S_{ty} - c\,S_y , $$
and the shift with the smallest RSS is kept (integer shifts only, no sub-sample refinement).

### 5. Output
$$ A_i = a_i\,H \quad\text{(ADC counts)}, \qquad \chi^2_i = \mathrm{RSS}_i/\sigma_i^2 \quad(\text{ndf} = n-3) . $$
Clean = passed the cut of step 3 (only 664 traces with a usable temperature reading pass, so its temperature fit
has the fewest points).

### Parameters
`chi2_threshold` (template cut) · `max_shift` (shift scan ±) · `chunk` (speed only).
