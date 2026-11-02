# GEWR

**Geographically and Elastically Weighted Regression** — R and RcppArmadillo source code.

This private repository contains package sources, execution scripts, configuration
files and test code. Manuscripts, study results, fitted objects, data files,
generated websites, binary package archives and machine-specific records are
kept outside the repository.

## Source layout

| Path | Purpose |
|---|---|
| `R/` | Functional distances, local regression, validation and run functions |
| `src/` | C++17 and RcppArmadillo numerical kernels |
| `scripts/bootstrap.R` | Portable source loading and local compilation |
| `scripts/run.R` | Existing simulation/application command-line runner |
| `scripts/run_local.sh` | Single-thread numerical-library launcher |
| `scripts/verify.R` | Verify a completed run supplied by the user |
| `config/` | Existing configuration sources and frozen seeds |
| `tests/` | Test definitions, without saved test results |
| `man/` | Package function documentation sources |

## Install from source

After cloning this private repository and providing the declared dependencies,
run `R CMD INSTALL .` from its root. The package requires R 4.3 or later and a
C++17 toolchain. No data acquisition or model run is triggered by installation.

## Execution interface

The existing runner accepts `--kind=simulation|application`,
`--mode=smoke|production`, `--config=PATH` and `--run=NEW_OUTPUT_DIRECTORY`.
Applications additionally require `--input=ANALYSIS_RDS`. Existing signatures,
overwrite checks and resume behaviour remain in the code. Choose a configuration
explicitly for the intended analysis; the included configurations are retained
source files, not a claim that every configuration represents the same study.

The runner writes generated outputs only when a user executes it. Keep those
outputs outside version control; the ignore rules exclude generated data,
results, archives and computer-specific session records.

The package also provides explicit cached tuning through `prepare_gewr_cache()`,
`tune_bandwidth_cached()` and `predict_gewr_cached()`. Existing interfaces and
defaults are unchanged. Consult the Rd help sources for arguments and units.

## Private access

Repository: <https://github.com/byuzbasi/gewr>. Access requires permission.
No GitHub Pages site or GitHub Actions execution is configured.
