# Baseline method

Port of `baseline_method.ipynb`. Code: `ampfit/methods/baseline.py`. No fit, no template, no clean selection.

### Amplitude
The highest sample after the baseline window, minus the baseline:
$$ A_i = \max_{j \,\ge\, L_b} s_i[j] \;-\; b_i , \qquad b_i = \frac{1}{L_b}\sum_{j<L_b} s_i[j] . $$
The sample where the maximum occurs, $j^*_i = \arg\max_{j\ge L_b} s_i[j]$, is stored as `peak_sample`.

### Why it is the worst estimator
- **It uses one sample.** All other samples of the pulse, which also carry information on $A$, are ignored, so the
  noise of that one sample enters fully: $\operatorname{Var}(A_i) \approx \sigma_i^2 + \sigma_{b}^2$.
- **It is biased upwards.** Near the top the pulse is almost flat over many samples; the maximum picks the one with
  the most positive noise. With $K$ nearly equal samples, $\langle \max \rangle \approx A + \sigma\,\langle\max_K z\rangle$
  (≈ $+2.5\sigma$ for $K \sim 100$). That is why its line centre is ≈ 11 ADC counts above the fitted methods.
- The size of the bias varies with the noise of each trace, which widens the line further.

### Clean selection
None: every trace counts as clean. The temperature correction is therefore fitted on all traces with a usable
reading; the robust fit gives pile-up traces zero weight.

### Parameters
None.
