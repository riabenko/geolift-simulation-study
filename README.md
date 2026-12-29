# Comparing geo experiment methods: a simulation study

A geo experiment runs a campaign in some markets and estimates its effect from the others. This repository measures how well eight methods do that. It generates panels of daily sales where the true lift is known, runs every method on them, and shows for each one:

- **False positive rate:** how often it finds an effect when there is none
- **Power:** how often it finds a lift that is there
- **Coverage:** how often its interval contains the true effect
- **Bias:** how far its estimates are off on average

Experiments are run and viewed in a Shiny app.

This is a fork of the companion code for [Recast's study](https://research.getrecast.com/geolift-sim-study) of Meta GeoLift, CausalPy, Google Matched Markets and Google CausalImpact ([getrecast/geolift-simulation-study](https://github.com/getrecast/geolift-simulation-study)). The fork adds the app, scenarios A5 to A9, a range of lifts, three more GeoLift intervals and synthetic difference-in-differences. It also [changes some settings](#differences-from-the-original-study), so its results don't have to match the published ones.

## Quick start

You need Python 3.12 and R 4.x. CausalPy also needs a C++ compiler, because PyTensor compiles its model: Xcode command line tools on macOS, Rtools on Windows, `r-base-dev` on Debian and Ubuntu.

```bash
git clone https://github.com/riabenko/geolift-simulation-study.git
cd geolift-simulation-study

# Python packages, in a virtual environment
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pip install -e .

# R packages
Rscript environment/install_packages.R

# Start the app
Rscript -e 'shiny::runApp("app", launch.browser = TRUE)'
```

In the app, choose scenarios, lifts, the number of datasets and methods, then press **Generate panels** and **Evaluate methods**. [app/README.md](app/README.md) covers the options, storage and a CausalPy fix for macOS.

### The geoliftlocal package

The four GeoLift methods need the R package geoliftlocal, which is not part of this repository. The script above installs it from [riabenko/causewise](https://github.com/riabenko/causewise), at the commit the app was tested with. It is plain R code, so it needs no compiler. To install only this package:

```bash
Rscript -e 'remotes::install_github("riabenko/causewise@ddf7389c4d57041180fe4c1d99a120da56e01bf0")'
```

Without it the app still starts and runs the other four methods. The GeoLift methods are then left out, including their stored results, and the Methods panel says why.

## Design

Each dataset has daily sales of several markets, for 90 days (except in scenario A4) before the test and 15 test days. Market sizes are log-normal. All markets share a trend of 0.1% a day (except in scenarios A5 and A6) and a weekly seasonality, and each has its own AR(1) noise. The scenarios mostly change one thing at a time:

| Scenario | Name | What differs from A1 |
|----------|------|-------------|
| A1 | Textbook | Nothing: the baseline |
| A2 | Outlier (5x) | The test market is 5 times larger, so no mix of controls reaches its level |
| A3 | Small donor pool | 9 control markets instead of 20 |
| A4 | Short pre-period | 30 days before the test instead of 90 |
| A5 | Varying trends | Every market has its own trend, drawn per dataset between −0.1% and +0.1% a day |
| A6 | Strong autocorrelation | No trend, and an autocorrelation of 0.9 instead of 0.3: noise of the same size that drifts for weeks |
| A7 | 5 test, 20 control | 5 test markets instead of 1 |
| A8 | 20 test, 20 control | 20 test markets instead of 1 |
| A9 | 20 test, 5 control | 20 test and 5 control markets |

In A7 to A9 the test markets are the ones closest to the median size. 

They are defined in `src/R/generate_panels.R`.

The app's defaults, all of which can be changed:

- **Lifts:** 0 to 7.5% in steps of 2.5%. Results at 0% give the false positive rate, the others the power curve.
- **Datasets:** 200 per scenario and lift. Dataset *i* is the same at every lift, apart from the lift itself.
- **Alpha:** 0.1, that is 90% intervals. Any alpha from 0.005 to 0.3 (in steps of 0.005) can be chosen without new fits.

## Methods

| Method | In one line |
|------|--------|
| GeoLift · block conformal | Synthetic control with ridge correction; interval from shifting the days in time |
| GeoLift · iid conformal | Same estimate; interval from shuffling the days at random |
| GeoLift · jackknife+ | Same estimate; interval from leaving out one day at a time |
| GeoLift · block placebo | Control markets rescaled first; interval from an AR(1) model of the errors on held-out blocks of days |
| CausalImpact | Bayesian structural time series with the control markets as predictors |
| CausalPy | Bayesian synthetic control |
| TBR (Matched Markets) | Regression of the test group's sales on the control group's |
| Synthetic difference-in-differences | Difference-in-differences with weights on markets and days; not available in A8 and A9 |

**[METHODS.md](METHODS.md)** describes each one, with its software and settings. The app shows the same file under **Details**, so that is the file to edit when a method changes. `tests/test_methods_doc.py` checks its main values against the code. The settings themselves are in `config/tools.yaml`.

## How the methods are compared

All methods are compared at the same alpha, 0.1 by default. The following choices ensure that result differences reflect estimator methodology, not pipeline artifacts:

| Decision | Choice | Rationale |
|----------|--------|-----------|
| Significance test | CI exclusion (all tools) | Two-sided: reject if CI excludes zero. The app uses the interval of the effect in sales units (level) for every method. CausalPy's stored `significant` field comes from its percent interval, which can disagree near zero, so the app doesn't use it. GeoLift's conformal p-value is recorded but not used for FPR/FNR. |
| CI width metric | Level-scale (absolute units) | Avoids confound from different counterfactual denominators across tools. |
| Coverage | Level-scale CIs vs true ATT | Computed identically for all tools in `compute_att.py`. |
| ATT % | Unified denominator (true counterfactual) | All tools use the same denominator for ATT%, not their own estimated counterfactual. |
| Conformal inference | Block and iid permutations (GeoLift), as separate methods | Block is deterministic and preserves the temporal dependence of the AR(1) noise; iid is GeoLift's default. |
| Random seeds | One per dataset (CausalPy, CausalImpact, iid conformal) | Reproducible fits. The other methods are deterministic. |
| Convergence monitoring | CausalPy only (rhat/ESS gating) | Each tool is used according to its ecosystem's best practices. CausalImpact uses bsts defaults (niter=2000) without post-hoc convergence filtering. |

## Results

**[results/](results/) has the charts and numbers saved from the app.** **Save to results folder**, above the charts, writes them for the methods shown, with the design in every file name: lifts, datasets per lift and alpha, plus the scenarios or methods if they aren't all included. The folder has 500 datasets per lift, lifts of 0 to 10% in steps of 2.5%, and alpha 0.1:

| File in `results/` | Content |
|--------------------|---------|
| [`bias_…png`](results/bias_lift_0_to_10_by_2.5_n500_alpha_0.1.png) | Error of the estimated lift, per method and scenario |
| [`false_positive_rate_…png`](results/false_positive_rate_lift_0_to_10_by_2.5_n500_alpha_0.1.png) | Share of datasets without a lift where an effect is found |
| [`coverage_…png`](results/coverage_lift_0_to_10_by_2.5_n500_alpha_0.1.png) | Share of intervals that contain the true lift |
| [`power_…png`](results/power_lift_0_to_10_by_2.5_n500_alpha_0.1.png) | Share of datasets where an effect is found, by lift |
| [`jackknife_switches_…csv`](results/jackknife_switches_lift_0_to_10_by_2.5_n500_alpha_0.1.csv) | How often GeoLift switched from conformal to jackknife+ |
| [`results_…csv`](results/results_lift_0_to_10_by_2.5_n500_alpha_0.1.csv) | All the numbers, one row per scenario, method and lift |

Saving the same design again replaces its files.

**The single fits and datasets are not in this repository.** The app keeps them in `data/` on your computer, in a folder per scenario and lift. It reuses them whenever the settings match, also when the number of datasets grows, so a run that was stopped continues where it ended.

**The original study's results, figures and analysis scripts** are in [its own repository](https://github.com/getrecast/geolift-simulation-study).

## Differences from the original study

- **Additions.** Scenarios A5 to A9, of which A7 to A9 have several test markets (5 vs 20, 20 vs 20 and 20 vs 5 controls), a range of lifts, three more GeoLift intervals and synthetic difference-in-differences.
- **geoliftlocal.** GeoLift runs through geoliftlocal, a changed version of [causewise](https://github.com/causewise/causewise) 3.0.1 (`e8155fd`), GeoLift's continuation under a new name with augsynth built in. It adds a faster ridge step and solver setup, a wider search for the ends of conformal intervals and block placebo intervals, and can skip the unused intervals of single days. It is on [riabenko/causewise](https://github.com/riabenko/causewise), and `environment/install_packages.R` installs it. The original results used GeoLift `4d2afd4` with augsynth `65c5a6f`; causewise differs from that at about the 1e-6 level.
- **Seeds and ATT scale.** Each scenario has its own seed number in `src/R/generate_panels.R` (`seed_ids`), so A1–A4 keep the original study's datasets, and renaming or adding a scenario doesn't change the others. With several treated geos, CausalImpact models the treated geos' average and Google MM divides its group total by the number of treated geos, so every tool reports a per-geo, per-period ATT.
- **A5 trends.** Each geo's daily growth rate is uniform on `trend_slope` ± `trend_slope_range`, 0 ± 0.001 in `src/R/generate_panels.R`. From the average pre-period day to the average test day a geo changes by about −5% to +5%; in A1 all geos grow by 5%. A different range gets its own data folder in the app.
- **A6 noise.** `autocorrelation = 0.9` in the scenario's entry in `src/R/generate_panels.R`; another value gets its own data folder. The daily innovations are scaled down (SD 0.457 instead of 1) so the noise has the same long-run size as in A1, and day 1 is drawn at that size. Only its persistence differs: about half of a deviation is left after a week, against 30% after one day in A1.
- **GeoLift variants** share the point estimate; only the interval differs. `geolift_iid` is seeded per iteration. When conformal finds no interval, GeoLift silently switches to jackknife+; the wrapper records this as `ci_fallback_jackknife`.
- **CausalImpact** uses `prior.level.sd = 0.1`; the original used the package default, 0.01. The default nearly fixes the level, so it misses most of the growth that all markets share and gives intervals that are too narrow.
- **CausalPy** treats the first test day as part of the test. The original script left it out of the effect and counted it as a day before the test when scaling the data, so its results differ from the original ones.

## Repository structure

```
geolift-simulation-study/
├── METHODS.md                     # What each method does and its settings (shown in the app)
├── app/                           # The Shiny app, its tests and its README
├── config/tools.yaml              # Settings of every method
├── src/
│   ├── R/
│   │   ├── generate_panels.R      # Generates the datasets; scenario definitions
│   │   ├── run_geolift.R          # GeoLift: block conformal, iid conformal, jackknife+
│   │   ├── run_block_placebo.R    # GeoLift: block placebo
│   │   ├── run_causalimpact.R     # CausalImpact
│   │   ├── with_alpha_grid.R      # Adds a method's interval at the other alphas
│   │   └── worker.R               # Keeps R sessions open between fits
│   └── python/
│       ├── run_tools.py           # Runs the chosen methods on each dataset, one result per fit
│       ├── run_causalpy.py        # CausalPy
│       ├── run_tbr.py             # TBR
│       ├── run_sdid.py            # Synthetic difference-in-differences
│       ├── compute_att.py         # True effects and coverage
│       └── data_converters.py     # Data formats of the packages
├── tests/                         # Python tests
├── environment/install_packages.R # Installs the R packages
├── requirements.txt               # Exact Python packages
├── pyproject.toml                 # Python project
└── results/                       # Charts and numbers saved from the app
```

## Tests

```bash
Rscript app/test_app.R 3 4 ci,tbr   # the app, with two fast methods
.venv/bin/python -m pip install pytest
.venv/bin/python -m pytest tests                             # wrappers, data conversion, METHODS.md
```
