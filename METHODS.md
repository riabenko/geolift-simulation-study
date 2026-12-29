# Methods

Every method estimates the average effect per test market and day over the 15 test days, from the 90 days before the test (30 in scenario A4). A result is significant if its interval excludes zero.

The default alpha is 0.1 (90% intervals). The app can show results at any alpha from 0.005 to 0.3, in steps of 0.005, without new fits: every fit stores what is needed for all of them.

The GeoLift methods use the R package geoliftlocal 3.0.1.9000, from [riabenko/causewise](https://github.com/riabenko/causewise) at commit `4b96e37cdd038b5c8b7be6fe6e4cb9aaed3ad0f9`. It is a changed version of [causewise](https://github.com/causewise/causewise) 3.0.1, the continuation of GeoLift, and includes augsynth's code for the model.

## GeoLift · block conformal

Estimates what the test market would have sold without the campaign from a weighted mix of control markets. The weights fit the days before the test, and a ridge correction removes part of the mismatch that is left. The effect is actual minus estimated sales, averaged over the test days.

The interval holds every constant daily effect that the test doesn't reject. For each candidate effect, it is subtracted from the test days and the model is refitted on all days. The effect is rejected if the errors of the test days are unusually large next to those of equally long stretches of days, taken in their order.

| Setting | Value |
|---|---|
| Software | geoliftlocal, `GeoLift()` |
| Model | Synthetic control with ridge correction (`model = "Ridge"`), market fixed effects, no covariates |
| Ridge penalty | Chosen for every dataset by leaving out one pre-test day at a time: the largest of 21 penalties whose error is within one standard error of the best |
| Conformal type | `block`: all shifts of the days in time, so no random draws |
| Test statistic | Sum of absolute daily effects, two-sided (`stat_test = "Total"`) |
| Candidate effects | 250 within 6 RMS (root mean square of the daily effects) of the estimate, plus 0; then further out, up to 50 RMS, until one is rejected |
| If every effect is rejected | GeoLift uses the jackknife+ interval instead. The table at the end of the app's results shows how often |

## GeoLift · iid conformal

Same model and estimate as block conformal; only the interval differs. An effect is rejected if the errors of the test days are unusually large next to those after shuffling the days at random. This assumes that days are independent.

| Setting | Value |
|---|---|
| Software | geoliftlocal, `GeoLift()` |
| Conformal type | `iid`: 1,000 random shuffles |
| Random seed | Dataset number |
| Everything else | As for block conformal |

## GeoLift · jackknife+

Same model and estimate as block conformal; only the interval differs. It leaves out one pre-test day at a time, refits the model, and notes its error on that day and its new estimate for the test. The interval comes from the quantiles of the new estimates plus and minus those errors.

The errors are those of single days, not of an average over the test, so the interval is usually wide.

| Setting | Value |
|---|---|
| Software | geoliftlocal, `GeoLift(method = "jackknife+")` |
| Model and ridge penalty | As for block conformal |
| Refits | One per pre-test day: 90 (30 in A4) |

## GeoLift · block placebo

GeoLift's model, but each control market is first rescaled to the test markets' average level before the test. Otherwise a mix of controls that is too small or too large misses part of the growth that all markets share, and counts it as lift.

For the interval, blocks of pre-test days are held out in turn and the model is refitted. Its errors on those days show how wrong it is when nothing happened. They are averaged per day, and an AR(1) model (each day's error depends on the day before) turns them into the uncertainty of an average over the test. The interval allows for not knowing the autocorrelation.

| Setting | Value |
|---|---|
| Software | geoliftlocal, `GeoLift(method = "block_placebo")`, with the refits in C++ |
| Model | As for block conformal |
| Rescaled controls | Yes (`scale_controls = TRUE`) |
| Ridge penalty | As for block conformal, and chosen again in every refit |
| Held-out blocks | 15 days (5 in A4): as long as the test, but at most a sixth of the days before it |
| Refits | One per possible first day of a block: 76 (26 in A4) |
| Autocorrelation | All values from 0 to 0.99, weighted by restricted likelihood with a flat prior |
| Distribution | t with pre-test days − 1 degrees of freedom: 89 (29 in A4) |

## CausalImpact

A Bayesian time series model of the test market's sales: a level that drifts over time, a weekly pattern, and a regression on the control markets that picks the useful ones. It is fitted to the days before the test and forecasts the test days. The effect is actual minus forecast sales.

The interval takes the quantiles of the average effect over the simulated forecasts.

| Setting | Value |
|---|---|
| Software | R package CausalImpact 1.4.1, which uses bsts (0.9.11 in our runs) |
| Weekly pattern | 7 seasons of 1 day |
| Sampling steps | 2,000, of which about the first 10% are dropped |
| Regression | Fixed coefficients, spike-and-slab prior that expects 3 useful controls and an R² of 0.8 (package defaults) |
| Drift of the level | `prior.level.sd` 0.1: prior standard deviation 0.1 of the data's. The package default is 0.01; Google's guide recommends 0.1 when in doubt. Too many false positives remain: at alpha 0.1, on 500 datasets per scenario, 14% in A1, 15% in A2, 14% in A3, 21% in A4, 14% in A5, 30% in A6 and 10% in A8 |
| Several test markets (A7 to A9) | Their daily average is the series that is modelled |
| Random seed | Dataset number |

## CausalPy

Bayesian synthetic control: a weighted mix of control markets, with weights that are at least 0 and sum to 1, fitted to the days before the test. The effect is actual minus predicted sales.

The interval is the shortest one that holds the chosen share of the simulated average effects (highest-density interval). The simulations include the noise of single days, but treat days as independent.

| Setting | Value |
|---|---|
| Software | Python package CausalPy 0.8.0 (`WeightedSumFitter`), with PyMC 5.28.1 and ArviZ 0.23.4 |
| Priors | Weights: Dirichlet(1, …, 1). Noise: half-normal with scale 1 (package defaults) |
| Scaling | Each market minus its pre-test average, divided by its pre-test standard deviation. Results are converted back to sales |
| Sampler | 4 chains, each with 1,000 warm-up and 1,000 kept draws; `target_accept` 0.8 |
| Convergence | R-hat below 1.01 and an effective sample size of at least 400 (bulk) and 200 (tails). Otherwise up to 2 more tries with 2 times the draws, and with `target_accept` 0.99 if R-hat is 1.05 or more |
| Several test markets (A7 to A9) | Each gets its own weights; the effect is their average |
| Random seed | Dataset number |
| Parallel work | With several workers, each fits one dataset on one core and runs its chains one after another. This doesn't change the results |

## TBR (Matched Markets)

Time-based regression: a straight line that predicts the test group's daily sales from the control group's total, fitted to the days before the test. The effect is actual minus predicted sales, divided by the number of test markets.

The interval is the regression's usual prediction interval. It treats days as independent.

| Setting | Value |
|---|---|
| Software | Python package [matched_markets](https://github.com/google/matched_markets) by Google, commit `5e3cd95`, class `TBR` |
| Tails | 2 |
| Cooldown days | Not used |
| Distribution | t with pre-test days − 2 degrees of freedom: 88 (28 in A4) |
| Choice of control markets | None: all of them are used |

## Synthetic difference-in-differences

Difference-in-differences with weights: the change in the test market from before to during the test, minus the change in the controls. Control markets that moved like the test market before the test, and earlier days that resemble the test period, count more.

For the interval, each control market is treated once as if it were the test market. The spread of these placebo effects is the standard error; the interval is the estimate plus and minus a normal quantile times it. With several test markets (A7), a placebo effect is the one of as many randomly drawn control markets instead.

| Setting | Value |
|---|---|
| Software | Python package diff-diff 4.4.0, class `SyntheticDiD` |
| Standard error, one test market | Placebo, each control market once, so no random draws |
| Placebo fits | One per control market: 20 (9 in A3) |
| Standard error, 5 test markets (A7) | The package's own placebo method: 200 random groups of 5 control markets, random seed 1 |
| Weight penalties | Package defaults, computed from the data as in the original paper |
| Not available | In A8 and A9: placebo effects need more control markets than test markets. The jackknife standard error was tested in A8 instead, but gave 29% false positives at alpha 0.1, so it isn't used |

## Software versions

The results come from these versions, on macOS with an Apple chip. The packages that each method runs on are listed with it.

| Software | Version |
|---|---|
| Python | 3.12 |
| NumPy and pandas | 2.3.5 and 3.0.1 |
| R | 4.6.1 |
| BoomSpikeSlab (the prior in CausalImpact's regression) | 1.2.7 |
| zoo (time series for CausalImpact) | 1.9-1 |

`requirements.txt` pins every Python package. `environment/install_packages.R` pins geoliftlocal and CausalImpact, and prints the versions of the R packages that CausalImpact uses.
