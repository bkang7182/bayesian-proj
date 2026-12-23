# Bayesian crack-growth forecasting

A Python study of how nine stress-corrosion measurements constrain a crack-growth forecast. Bayesian regression estimates a correction to a published physical rate law and carries uncertainty in that correction through three hypothetical exposure schedules.

![Projected crack extension over 100 hours for three chemistry schedules](results/trajectories.svg)

The switch scenario uses case 9 chemistry for 50 hours, followed by case 1 chemistry for 50 hours. Each shaded band contains the central 90% of projected median growth paths under coefficient uncertainty. The assumed stress intensity is fixed at 31 MPa√m.

### Simulated crack extension at 100 hours

| Chemistry schedule | Median extension (µm) | Central 90% interval (µm) |
|---|---:|---:|
| Case 1 throughout | 5.0 | 2.5–10.0 |
| Case 9 for 50 h, then case 1 for 50 h | 24.3 | 15.4–39.2 |
| Case 9 throughout | 42.8 | 25.5–73.7 |

[Full simulated trajectories in millimeters](results/trajectories.csv)

## Results

| Held-out chemistry test | Log₁₀ RMSE ↓ | 90% interval coverage | Mean log predictive density ↑ |
|---|---:|---:|---:|
| Single correction | 0.392 | 7/9 | −1.679 |
| Correction varies with repassivation exponent | 0.364 | 7/9 | −1.577 |

Both models missed cases 8 and 9, which belong to the same withheld gas mixture. The measured rates for cases 8 and 9 were 2.2 and 1.6 times the slope model’s respective upper 90% interval bounds. Both cases had repassivation exponents within the training range for that fold, so checking that range alone would have flagged neither miss. Testing at multiple initial stress intensities would answer a different open question: how the correction changes with loading. The nine experiments here all share one initial value.

### Reading the result files

| File | What the values represent |
|---|---|
| [Held-out predictions](results/slope_prior_1.0_heldout.csv) | Compare each measured rate (`observed`, mm/s) with the model estimate (`prediction`, mm/s) made while its chemistry group was withheld. |
| [Rate intervals](results/rate_intervals.csv) | The fit uses all nine cases. For each case, `latent_rate` summarizes uncertainty in the underlying median rate (mm/s). `new_rate_predictive` also includes variation expected for another observation. |
| [Simulated trajectories](results/trajectories.csv) | At each elapsed time (`hours`), `low90`, `median`, and `high90` summarize simulated cumulative crack extension in mm. |

## Reproduce the analysis

Run from the folder containing `project.py` with Python 3.10 or later. The analysis uses the standard library.

```sh
python -m unittest test_project.py
python project.py
```

[Implementation](project.py) · [Input data](data.csv) · [Posterior and methods](METHODS.md)

## Data and scope

The observations are nine published rates for sensitized 304 stainless steel at 288 °C. The physical baseline uses equations 1–2 and Table 3. Table 4 gives the rates, and Figure 5 supplies the case-specific repassivation exponents. All three time histories are simulations.

Peng, Kwon & Shoji (2004), *Journal of Nuclear Materials* 324, 52–61. [Read the paper](https://doi.org/10.1016/j.jnucmat.2003.09.008).
