# Comparing Geo-Experiment Tools: A Monte Carlo Simulation Study

Companion code for [Recast's](https://research.getrecast.com/geolift-sim-study) study comparing four geo-experiment estimation tools — Meta GeoLift, CausalPy, Google Matched Markets, and Google CausalImpact — across realistic stress-test scenarios. The study runs 1,000 Monte Carlo iterations per scenario (32,000 total model fits) using a shared-trend DGP with AR(1) noise, weekly seasonality, and log-normal geo baselines.

The full technical report and executive summary are available on Recast's platforms.

## Repository Structure

```
geolift-simulation-study/
├── config/
│   └── tools.yaml                     # Tool configs equalized at 95% confidence
├── src/
│   ├── R/
│   │   ├── generate_panels.R          # Parameterized DGP panel generation
│   │   ├── run_geolift.R             # GeoLift wrapper via causewise (augmented SC + conformal / jackknife+)
│   │   ├── run_causalimpact.R        # CausalImpact wrapper (BSTS)
│   │   ├── run_synthdid.R            # synthdid wrapper (synthetic DiD, placebo SE)
│   │   ├── run_block_placebo.R       # GeoLift fit with a block placebo interval
│   │   └── with_alpha_grid.R         # Runs an R wrapper and adds its interval at other alphas
│   └── python/
│       ├── run_tools.py               # Pipeline orchestration (all tools)
│       ├── run_causalpy.py            # CausalPy wrapper (Bayesian SC)
│       ├── run_google_mm.py           # Google Matched Markets wrapper (TBR)
│       ├── compute_att.py             # ATT extraction utilities
│       └── data_converters.py         # Panel format converters
├── app/                               # Shiny app that runs the experiments (app/README.md)
├── analysis/                          # Analysis of the study's own results (not used by the app)
│   ├── compute_metrics.py             # Coverage, bias, CI width, power/FPR
│   ├── generate_tables.py             # Markdown result tables
│   ├── plot_forest.py                 # ATT forest plot (article figure)
│   ├── plot_ci_gallery.py             # CI gallery plot (article figure)
│   └── audit_metrics.py              # Independent metrics audit
├── tests/
│   ├── test_compute_att.py            # ATT computation unit tests
│   └── test_data_converters.py        # Data format converter unit tests
├── results/
│   ├── raw/results.jsonl              # Per-iteration results (32,000 records)
│   └── aggregated/                    # Summary tables (CSV + markdown)
├── figures/                           # Generated plots (PNG)
├── environment/
│   └── install_packages.R             # R dependency bootstrapping
├── VERSIONS.md                        # Tool & dependency version manifest
├── renv.lock                          # R package versions of the original study
├── pyproject.toml                     # Python dependencies
└── requirements.txt                   # Frozen Python dependencies (exact versions)
```

### Script Reference

| Script | Purpose |
|--------|---------|
| `src/R/generate_panels.R` | Parameterized DGP — generates synthetic geo-level panels with shared trend, AR(1) noise, weekly seasonality, and log-normal baselines. Outputs parquet files per scenario/effect/iteration. |
| `src/python/run_tools.py` | Method runner — started by the app; feeds each panel to the chosen methods and writes one result per fit to JSONL, so an interrupted run can continue. |
| `src/python/run_causalpy.py` | CausalPy wrapper — Bayesian SC with Dirichlet prior, convergence monitoring (rhat/ESS), retry logic. Extracts posterior predictive (y_hat). |
| `src/python/run_google_mm.py` | Google Matched Markets wrapper — TBR regression via `matched_markets` package. Deterministic (OLS). |
| `src/R/run_geolift.R` | GeoLift wrapper — Augmented SC (Ridge) via the causewise package; block conformal by default, iid conformal or jackknife+ via `--method` / `--conformal_type`. Called as R subprocess. |
| `src/R/run_causalimpact.R` | CausalImpact wrapper — BSTS (local level + spike-and-slab). Called as R subprocess. |
| `src/R/run_synthdid.R` | synthdid wrapper — synthetic difference-in-differences with a placebo-SE interval. Called as R subprocess. |
| `src/R/run_block_placebo.R` | Block placebo wrapper — GeoLift's ASCM fit (via causewise) with an interval from held-out pre-period blocks. Called as R subprocess. |
| `src/R/with_alpha_grid.R` | Runs `run_geolift.R` or `run_causalimpact.R` unchanged and adds the interval at a grid of alphas. Used by the Shiny app. |
| `src/python/compute_att.py` | ATT normalization — computes true ATT from DGP counterfactuals, checks coverage on level-scale CIs. |
| `src/python/data_converters.py` | Format converters — transforms canonical long-format panels to CausalPy (wide), Google MM (TBR), and GeoLift (location/date/Y) formats. |
| `analysis/compute_metrics.py` | Aggregates raw JSONL results into per-cell metrics: ATT, bias, coverage, FNR, FPR, CI width. |
| `analysis/generate_tables.py` | Generates markdown and CSV result tables per scenario from aggregated metrics. |
| `analysis/plot_forest.py` | ATT forest plot — article figure showing point estimates and CIs across tools and scenarios. |
| `analysis/plot_ci_gallery.py` | CI gallery — article figure showing credible/confidence interval bands for sampled iterations. |
| `analysis/audit_metrics.py` | Recomputes every metric from the raw results and compares it with `metrics.csv`. |

The `analysis/` scripts read the study's own results in `results/`, not the app's.

### How it works

The app writes synthetic panels with `src/R/generate_panels.R`, then starts `src/python/run_tools.py`, which feeds each panel to the chosen methods and stores one result per fit. The app computes coverage and power from the stored results.

## Running experiments

Experiments are run through the Shiny app in `app/`: choose scenarios, lift, number of datasets, methods and alpha, generate the panels, run the methods, and see coverage and power.

### Prerequisites

- Python 3.12
- R 4.x

### Setup

```bash
git clone https://github.com/riabenko/geolift-simulation-study.git
cd geolift-simulation-study

# Python packages, in a virtual environment
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pip install -e .

# R packages
R_PROFILE_USER=/dev/null Rscript environment/install_packages.R
```

### Start the app

From the repository root:

```bash
R_PROFILE_USER=/dev/null Rscript -e 'shiny::runApp("app", launch.browser = TRUE)'
```

`R_PROFILE_USER=/dev/null` skips the repository's `.Rprofile`, which expects an renv library that this setup doesn't use.

See [app/README.md](app/README.md) for storage and reuse, alpha, options and a CausalPy fix for macOS.

### Where results are stored

The app keeps its panels and results in `data/` (not committed) and reuses them whenever the settings match, also when the number of datasets grows.

The study's own results for A1–A4 are committed in `results/raw/results.jsonl`, with summary tables in `results/aggregated/` and figures in `figures/`. The app reuses them where the settings match. It never changes them.

### Tests

```bash
R_PROFILE_USER=/dev/null Rscript app/test_app.R 3 4 ci,tbr   # the app, with two fast methods
.venv/bin/python -m pip install pytest
.venv/bin/python -m pytest tests                             # ATT and data conversion
```

## Scenarios

| Scenario | Name | Stress Test |
|----------|------|-------------|
| A1 | Textbook | Clean data, well-behaved donor pool (baseline) |
| A2 | Outlier (5x) | Treated geo inflated 5x — convex hull violation |
| A3 | Small donor pool | 10 total geos (1 treated + 9 controls) — sparse pool |
| A4 | Short pre-treatment | 30 pre-treatment days instead of 90 — data scarcity |
| A5 | 20 vs 20 | A1 with 20 treated + 20 control geos (treated = the 20 geos closest to the median) — multi-geo test |

Each scenario is run under two effect conditions: *null* (0%, for false positive rate calibration) and *effect* (7.5% lift, for power and bias assessment).

## Tools

| Tool | Method | Implementation |
|------|--------|----------------|
| Meta GeoLift (causewise) | Augmented Synthetic Control (Ridge + conformal inference) | R package `causewise` via subprocess |
| CausalPy | Bayesian Synthetic Control (Dirichlet-weighted) | Python, PyMC backend |
| Google Matched Markets | Time-Based Regression (TBR) | Python package |
| Google CausalImpact | BSTS (local level + spike-and-slab regression) | R package via subprocess |
| Meta GeoLift (jackknife+) | Same as Meta GeoLift, CI from `method = "jackknife+"` | R package via subprocess |
| Meta GeoLift (iid conformal) | Same as Meta GeoLift, `conformal_type = "iid"` (GeoLift default) | R package via subprocess |
| synthdid | Synthetic difference-in-differences, placebo SE (100 replications) | R package (GitHub) via subprocess |
| Meta GeoLift (block placebo) | Same fit as Meta GeoLift; CI = ATT ± t(df) × RMS of placebo effects from held-out pre-period blocks | R (causewise) via subprocess |

All tools are configured at 95% confidence for fair comparison; the app can also show other levels. See `config/tools.yaml` for full configuration details.

## Configuration

Tool configurations are defined in `config/tools.yaml` — tool versions, hyperparameters, and inference settings. Scenario definitions are in `src/R/generate_panels.R`.

## Equalization Protocol

All tools are configured at 95% confidence for fair comparison. The following choices ensure that result differences reflect estimator methodology, not pipeline artifacts:

| Decision | Choice | Rationale |
|----------|--------|-----------|
| Significance test | CI exclusion (all tools) | Two-sided: reject if CI excludes zero. GeoLift's conformal p-value is recorded but not used for FPR/FNR. |
| CI width metric | Level-scale (absolute units) | Avoids confound from different counterfactual denominators across tools. |
| Coverage | Level-scale CIs vs true ATT | Computed identically for all tools in `compute_att.py`. |
| ATT % | Unified denominator (true counterfactual) | All tools use the same denominator for ATT%, not their own estimated counterfactual. |
| Conformal inference | Block permutations (GeoLift) | Deterministic; preserves temporal dependence from AR(1) DGP. |
| MCMC seeding | Per-iteration seed (CausalPy, CausalImpact) | Bitwise reproducibility. Google MM is deterministic (OLS). GeoLift block conformal is deterministic. |
| Convergence monitoring | CausalPy only (rhat/ESS gating) | Each tool is used according to its ecosystem's best practices. CausalImpact uses bsts defaults (niter=2000) without post-hoc convergence filtering. |

## Notes on scenario A5 and the added tools

- **causewise.** GeoLift runs through [causewise](https://github.com/causewise/causewise) 3.0.1 (`e8155fd`), GeoLift's continuation under a new name with augsynth built in. The original results used GeoLift `4d2afd4` with augsynth `65c5a6f`; the two differ at about the 1e-6 level.
- **A5 seeds and ATT scale.** A5 is appended after A4, so A1–A4 regenerate byte-identically. With several treated geos, CausalImpact models the treated geos' average and Google MM divides its group total by the number of treated geos, so every tool reports a per-geo, per-period ATT.
- **GeoLift variants** share the point estimate; only the interval differs. `geolift_iid` is seeded per iteration. When conformal finds no interval, GeoLift silently switches to jackknife+; the wrapper records this as `ci_fallback_jackknife`.
- **synthdid** is n/a in A5: its placebo SE needs more control geos than treated geos.
- **Block placebo** refits GeoLift's model with each test-length block of the pre-period held out; df = floor(pre days / test days) − 1. It needs df ≥ 2, so it is n/a in A4 (30 pre days, 15 test days).
