# Version Manifest

Stack used in the Monte Carlo comparison study.

## Platform

| Component | Version |
|-----------|---------|
| OS | macOS (ARM64, Darwin) |
| Python | 3.12.8 |
| R | (captured at install time — run `R --version`) |

## Main Tools

| Tool | Version | Source |
|------|---------|--------|
| CausalPy | 0.8.0 | PyPI |
| Google matched_markets (TBR) | commit `5e3cd95` | GitHub `google/matched_markets` |
| geoliftlocal (GeoLift) | 3.0.1.9000, commit `4b96e37cdd038b5c8b7be6fe6e4cb9aaed3ad0f9` | GitHub `riabenko/causewise`, a changed version of causewise 3.0.1 (`e8155fd`) (earlier results: causewise, GeoLift `4d2afd4`) |
| CausalImpact | 1.4.1 | CRAN |

## Key Transitive Dependencies

### Python

See `requirements.txt` for the full frozen dependency list (89 packages).

| Package | Version | Role |
|---------|---------|------|
| PyMC | 5.28.1 | MCMC engine for CausalPy |
| ArviZ | 0.23.4 | Diagnostics + HDI for CausalPy |
| NumPy | 2.3.5 | Numerical computation |
| pandas | 3.0.1 | Data manipulation |
| diff-diff | 4.4.0 | synthdid (synthetic difference-in-differences) |
| matplotlib | 3.10.8 | Plotting |

### R

| Package | Role |
|---------|------|
| augsynth | Built into geoliftlocal (no separate install; earlier results used augsynth `65c5a6f`) |
| bsts | BSTS engine for CausalImpact |
| BoomSpikeSlab | Spike-and-slab prior for bsts |
| zoo | Time series indexing for CausalImpact |

R package versions are printed by `environment/install_packages.R` — check install output for exact versions.
