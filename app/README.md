# Shiny app

Runs the simulation study from the browser: choose scenarios, lift, number of
datasets, methods and alpha; generate the panels; run the methods; and see
coverage and power per method and scenario. Every run is stored and reused.

It uses the study's own code (`src/R/generate_panels.R`,
`src/python/run_tools.py`, `config/tools.yaml`) and never writes to `panels/`
or `results/`.

## Start

From the repository root, after the setup in the [main README](../README.md#setup):

```bash
R_PROFILE_USER=/dev/null Rscript -e 'shiny::runApp("app", launch.browser = TRUE)'
```

- **R packages:** `environment/install_packages.R` installs all of them.
  `R_PROFILE_USER=/dev/null` skips the repository's `.Rprofile`, which expects
  an renv library. Packages the methods need are also found in an optional
  `.r-lib/` folder in the root.
- **Python:** `.venv/bin/python`, or set `GEOSIM_PYTHON`.
- **CausalPy on macOS:** if PyTensor fails to compile with
  `ld: library 'd64' not found`, put a wrapper script around `clang++` that
  drops the `-ld64` argument, and start the app with
  `PYTENSOR_FLAGS="cxx=/path/to/wrapper"`.

Keep the page open while methods run: closing or reloading it stops the run.
Finished fits are kept, and the next run continues from there.

## Storage and reuse

```
data/<scenario>_<hash>/          hash of the scenario's data settings
  params.json                    the settings behind the hash
  lift_<effect>/, null/          "null" = no lift, shared by all lifts
    panels/
    results/<method>_<hash>.jsonl        one line per fit; hash of the method's settings
    results/<method>_<hash>_alphas.csv   its interval at other alphas
    results/params.json
```

- **Same settings, same folder.** Changing a data or method setting starts new
  files; changing it back finds the old ones. Nothing is deleted.
- **What counts as a setting:** the data-generating settings, and per method its
  `config/tools.yaml` section (comments ignored) and its wrapper script
  (comment lines ignored). The code in `run_tools.py`, and package versions
  other than those listed in `tools.yaml`, are not part of it: use Re-evaluate
  after such a change.
- **Number of datasets.** Each panel's seed depends only on scenario and
  iteration, so N datasets are always iterations 1 to N. A larger N adds the
  missing ones; a smaller N uses the first ones. The maximum is 9,999.
- **Study results.** `results/raw/results.jsonl` is reused at a 7.5% lift, and
  its no lift part at any lift, as long as the settings match
  `study_fingerprints.json`. Update that file only when those results are rerun.
- **Re-evaluate** moves the chosen results to `archived_<time>_...` files and
  runs them again.

`GEOSIM_DATA` changes the storage folder, `GEOSIM_CONFIG` the tools file.

## Alpha

Fits use the alpha in `config/tools.yaml` (0.05). The app offers 0.005 to 0.3
in steps of 0.005:

- **Block placebo, TBR, synthdid:** rescaled exactly from the stored interval.
- **GeoLift block conformal, iid conformal and jackknife+, CausalImpact,
  CausalPy:** each fit also stores its interval at all of these alphas.
  `src/R/with_alpha_grid.R` does this for the R methods, from values they
  compute anyway. Results stored without it, such as the study's own, need one
  more run the first time another alpha is chosen.

Not available: synthdid in A5 (needs more controls than treated geos) and block
placebo in A4 (30 pre-period days are only two test lengths).

## Test

```bash
R_PROFILE_USER=/dev/null Rscript app/test_app.R 3 4 ci,tbr   # a few minutes
R_PROFILE_USER=/dev/null Rscript app/test_app.R 4 4          # all methods, slow
```

Arguments: datasets per scenario, workers, methods (`bc`, `iid`, `jk`, `bp`,
`ci`, `cpy`, `tbr`, `sdid`). It uses its own data folder, `data/app_test*`.
