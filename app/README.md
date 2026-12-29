# Shiny app

Runs the simulation study from the browser: choose scenarios, a range of lifts,
the number of datasets per lift, methods and alpha; generate the panels; run the
methods; and see bias, the false positive rate, coverage and power per method and
scenario. Every run is stored and reused.

It uses the study's own code (`src/R/generate_panels.R`,
`src/python/run_tools.py`, `config/tools.yaml`) and never writes to `panels/`
or `results/`.

## Start

From the repository root, after the setup in the [main README](../README.md#quick-start):

```bash
R_PROFILE_USER=/dev/null Rscript -e 'shiny::runApp("app", launch.browser = TRUE)'
```

- **R packages:** `environment/install_packages.R` installs all of them. Without
  geoliftlocal the app starts without the four GeoLift methods and says so; the
  other methods work as usual.
  `R_PROFILE_USER=/dev/null` skips the repository's `.Rprofile`, which expects
  an renv library. Packages the methods need are also found in an optional
  `.r-lib/` folder in the root.
- **Python:** `.venv/bin/python`, or set `GEOSIM_PYTHON`.
- **CausalPy on macOS:** if PyTensor fails to compile with
  `ld: library 'd64' not found`, put a wrapper script around `clang++` that
  drops the `-ld64` argument, and start the app with
  `PYTENSOR_FLAGS="cxx=/path/to/wrapper"`.

With several parallel workers, each CausalPy fit gets a process of its own and
runs its chains one after another. Each worker keeps a compile cache in
`~/.pytensor`, so the first fits of a new worker or a new problem size are slower.

Fits run by lift, then by scenario, then by method: at the lowest lift, every
method in the first scenario, then in the next one, and so on; then the next
lift. Panels are generated in the same order.

Keep the page open while methods run: closing or reloading it stops the run.
Finished fits are kept, and the next run continues from there.

**Details**, in the Methods panel, describes every method: how it works, the package
behind it and its settings. It shows [METHODS.md](../METHODS.md), so edit that file
when a method or a setting changes. `tests/test_methods_doc.py` checks its main
values against `config/tools.yaml` and the code.

## Lifts and results

Every scenario has N datasets (200 by default) at each lift from From to To in
steps of Step: 0, 2.5, 5 and 7.5% by default. Other lifts, such as 1 or 15, can be
added. Dataset i is the same at every lift apart from the lift itself, so the
curves are smoother than with separate datasets, and their points aren't
independent.

- **Bias of the estimated lift:** box plots of the estimated minus the true effect
  of every dataset, one box per method, in sales per day per treated market. A box
  to the right of zero means that the method tends to overestimate. The numbers and the CSV give the average
  (bias) with 95% limits, a t interval over datasets, and the root mean squared
  error (RMSE), next to what a treated market sells per day without the lift. A
  dataset's error is the same at every lift, so the lifts are combined and each
  dataset counts once.
- **False positive rate:** share of datasets at 0% lift whose interval, in
  sales units, excludes zero, with 95% Wilson limits. It should be close to alpha
  (dashed line).
- **Coverage, all lifts together:** share of intervals that contain the true
  lift, over all datasets and lifts. A dataset's results at different lifts are
  related, so the 95% limits are clustered by dataset: more lifts narrow them
  only as far as the results differ between lifts. The median
  interval widths are listed under this chart, in % of what the treated geos would
  have had without the lift.
- **Power by lift:** share of datasets whose interval, in sales units, excludes zero. At 0% this is
  the false positive rate. The bars are 95%
  Wilson limits.
- **Switches to jackknife+:** a table with the share of block and iid conformal fits whose interval
  is a jackknife+ one. GeoLift does this without saying so if the conformal test
  rejects every effect. All GeoLift methods share one model fit, so the app
  recognises a switch by comparing the interval with the stored jackknife+ result
  of the same dataset at the same alpha. Datasets without one are left out.

**Download results (CSV)** has one row per scenario, method and lift.

## Storage and reuse

```
data/<scenario>_<hash>/          hash of the scenario's data settings
  params.json                    the settings behind the hash
  null/, lift_<percent>/         "null" = 0% lift; one folder per lift
    panels/
    results/<method>_<hash>.jsonl        one line per fit; hash of the method's settings
    results/<method>_<hash>_alphas.csv   its interval at other alphas
    results/params.json
```

- **Another range of lifts** reuses the lifts it shares with earlier ones.
- **Same settings, same folder.** Changing a data or method setting starts new
  files; changing it back finds the old ones. Nothing is deleted.
- **What counts as a setting:** the data-generating settings, and per method its
  `config/tools.yaml` section (comments ignored) and its wrapper script
  (comment lines ignored). The code in `run_tools.py`, and package versions
  other than those listed in `tools.yaml`, are not part of it: use Re-evaluate
  after such a change.
- **GeoLift methods run on geoliftlocal**, a changed version of causewise 3.0.1
  on [riabenko/causewise](https://github.com/riabenko/causewise), at commit
  `4b96e37cdd038b5c8b7be6fe6e4cb9aaed3ad0f9`. Intervals are the
  same as with causewise, which the app used before, except for the random
  shuffles of iid conformal. `equivalent_settings.json` therefore points its
  settings to the earlier hashes: earlier results stay valid, and new ones go
  into the same files. The `params.json` there still names causewise. After
  changing geoliftlocal in a way that changes intervals, use Re-evaluate.
- **Block placebo** rescales each control market to the treated markets'
  pre-period average before the fit (geoliftlocal's `scale_controls`), and gets
  its interval from an AR(1) model of the errors on held-out blocks. Until
  2026-12-28 there were two versions with a simpler interval, with and without
  rescaling. Their results stay in `geolift_block_placebo_276c1610` and
  `geolift_block_placebo_scaled_4e941b7f` files, which the app no longer reads.
- **Intervals of single test days** aren't used here and aren't computed
  (`DailyConfidenceIntervals = FALSE`), which makes the fits faster.
- **Ends of conformal intervals.** GeoLift looks for them within 6 RMS (root
  mean square of the daily effects) of the estimate. If the test still accepts
  an effect there, geoliftlocal goes on until an effect is rejected, up to 50
  RMS. `src/R/with_alpha_grid.R` does this for every alpha at once. If nothing
  is rejected, the interval has no limit on that side: null with
  `ci_open_lower` or `ci_open_upper` in the results, `-inf` or `inf` in the
  alphas file. It counts as covering everything on that side, and the results
  page says how many there are.
- **Number of datasets.** Each panel's seed depends only on scenario and
  iteration, so N datasets are always iterations 1 to N. A larger N adds the
  missing ones; a smaller N uses the first ones. The maximum is 9,999.
- **Study results.** `results/raw/results.jsonl` is reused at the lifts
  0 and 7.5%, as long as the settings match
  `study_fingerprints.json`. Update that file only when those results are rerun.
- **Re-evaluate** moves the chosen results to `archived_<time>_...` files and
  runs them again.

`GEOSIM_DATA` changes the storage folder, `GEOSIM_CONFIG` the tools file.

## Alpha

The default is 0.1 (90% intervals). Any alpha from 0.005 to 0.3, in steps of 0.005, can be chosen
without new fits. The `alpha` in `config/tools.yaml` (0.05) is only the one that each fit's main
interval is stored at; results at the chosen alpha come from:

- **TBR, synthetic difference-in-differences:** rescaled exactly from the stored interval.
- **GeoLift methods, CausalImpact, CausalPy:** each fit also stores its interval at all of these alphas.
  `src/R/with_alpha_grid.R` does this for the R methods, from values they
  compute anyway. Results stored without it, such as the study's own, need one
  more run the first time another alpha is chosen. Block conformal has no limits
  at all for alpha up to 1 / number of days (0.02 in A4, 0.005 elsewhere): its
  p-value can't be smaller.

Not available: synthetic difference-in-differences in A8 and A9. Its placebo standard error
needs more control than test markets, and with the jackknife one 29% of A8 datasets
gave a false positive at alpha 0.1 (tested on 500 datasets on 2026-12-28).

## Test

```bash
R_PROFILE_USER=/dev/null Rscript app/test_app.R 3 4 ci,tbr   # a few minutes
R_PROFILE_USER=/dev/null Rscript app/test_app.R 4 4          # all methods, slow
```

Arguments: datasets per lift, workers, methods (`bc`, `iid`, `jk`, `bp`,
`bps`, `ci`, `cpy`, `tbr`, `sdid`). It uses its own data folder, `data/app_test*`.
