# Latent Patterns

Latent Patterns simulates reaction–diffusion development in F2 populations to study how measurement choice, developmental timing and acquisition resolution affect genetic discovery.

[Browse the figures](figures/) · [Find the data and code for a figure](docs/figure_sources.csv) · [Explore the arrays](docs/data_access.md)

## Reproduce the results

Both reproduction paths require the frozen input archive in `data/raw/`. The archive is about 0.9 GB and is currently available locally. A public download is pending. The figures, assay definitions and analysis code can be browsed directly in this repository.

From the repository root, install the Python 3.12 environment and verify the inputs:

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python scripts/verify.py
```

**Rebuild the tables and figures from saved observations and scans.**

```sh
.venv/bin/python scripts/reproduce.py
.venv/bin/python scripts/figures.py
```

The numerical summaries are in `build/paper_numbers.json`, the 13 tables are in `build/`, and the plots are in `build/figures/`.

**Regenerate the simulations and analyses from seeds.** This path also requires a C compiler (`cc`) and about 10 GB of free space for generated files.

```sh
.venv/bin/python scripts/paper_pipeline.py --workers 6
```

The pipeline writes checkpoints under `build/from_seed/` and compares the regenerated tables with the archived-data results. See the [pipeline guide](docs/full_pipeline.md) for individual study commands and the [cohort and calibration table](docs/cohorts_and_calibration.csv) for the populations and permutation tests behind each figure.

## Repository guide

| To find | Go to |
|---|---|
| Data figures and captions | [figures/](figures/) |
| The 50 assays and their definitions | [definitions/](definitions/) |
| Study parameters and random seeds | [configs/](configs/) |
| Population genetics, molecular fields and assays | [simulator/](simulator/) |
| Developmental time series and mapping | [pipeline/](pipeline/) |
| Benchmark, panel, intervention and coarse-acquisition analyses | [workflows/](workflows/) |
| Reference values used to reproduce and validate results | [evidence/](evidence/) |
| Runnable commands and regression tests | [scripts/](scripts/) and [tests/](tests/) |

[License](LICENSE)
