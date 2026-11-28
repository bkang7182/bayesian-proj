# Bayesian inference and projection methods

## From measured rates to a forecast

The experiments used sensitized 304 stainless steel at 288 °C. Peng, Kwon and Shoji report their chemistry and measured rates in Table 4 and assign a repassivation exponent, *m*, to each case in Figure 5. The baseline combines their equations 1 and 2 with constants from Table 3. [Dataset](data.csv) · [Physical model in the source paper](https://doi.org/10.1016/j.jnucmat.2003.09.008)

For each experiment, the program calculates the log ratio of the measured rate to the physical prediction. It fits two explanations for that difference. The first applies one correction to all cases. The second lets the correction vary linearly with *m*. A Bayesian fit gives a distribution of plausible corrections and a distribution for the unexplained scatter between observations.

For the second model, the predictor vector is x = [1, (m − 0.8)/0.1]. If β contains the intercept and slope, the fitted log ratio has mean xᵀβ and residual variance σ². The prior on β has mean zero and covariance σ²τ²I. The prior on σ² is inverse-gamma with shape 2 and scale 0.5. These are statistical choices. The code compares τ = 0.5, 1 and 2 to see how sensitive the result is to the prior. This model admits an exact posterior update, so its coefficients can be sampled directly.

Each draw of the coefficients gives one positive rate per condition. The program integrates da/dt = rate, where *a* is extension in millimeters and starts at zero. It uses the same draw on both sides of a chemistry switch. That keeps the two segments consistent with one set of coefficients. The scenarios freeze K at the common initial value of 31 MPa√m. The source experiments held load constant, which allows K to change with crack geometry.

## Reading the uncertainty

The rate output includes two intervals per case. The **credible interval** describes uncertainty in the underlying median rate. The **predictive interval** also includes residual variation and describes the spread expected for a new measured rate. The trajectory plot uses the first kind. Its bands assume a fixed physical law and published *m* values. No switched time history was measured, and several chemistry variables change together when switching cases.

## What happened on held-out experiments?

The program keeps cases with identical gas concentrations together and withholds one chemistry group at a time. With the default prior scale of one, the results were:

| Correction | RMSE in log₁₀ rate | Rates inside 90% predictive interval | Mean log predictive density |
|---|---:|---:|---:|
| One multiplier | 0.392 | 7 of 9 | −1.679 |
| Multiplier varies with *m* | 0.364 | 7 of 9 | −1.577 |

Allowing a slope slightly improved the point predictions and the predictive density score. Both models missed two observations with their nominal 90% intervals. Nine cases give a coarse check on coverage. The rows all come from one published table, so performance on an independent study remains open.

## What would another experiment tell us?

Consider an extra stress-intensity correction (K/31) raised to an unknown power. Every observation here starts at K = 31, so this factor always equals one, whatever power we choose. With an independent prior, the data leave the distribution of that power exactly where it started. Tests at several stress intensities would give the exponent a chance to affect the predictions. Repeated crack-length measurements on each specimen would also let us test whether the rate changes over time.

The project uses Python's standard library for inference and simulation. The questions about forecasting, parameter identification and uncertainty connect it to the dynamical-systems work that motivated the project. [Basis's introduction to Dynestyx](https://www.basis.ai/blog/dynestyx/)
