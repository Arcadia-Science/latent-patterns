# Latent Patterns

Latent Patterns simulates reaction–diffusion development in F2 populations to study how measurement choice, developmental timing and acquisition resolution affect genetic discovery.

[Browse the figures](figures/) · [Find the data and code for a figure](docs/figure_sources.csv) · [Explore the arrays](docs/data_access.md)

## Installation

The code accompanies *What makes a biological measurement informative?* Use Python 3.12 and a C compiler available as `cc`. From the repository root:

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.lock.txt
python scripts/verify.py
```

## Try one individual

```sh
python scripts/smoke_simulator.py
```

Open `build/simulator_smoke/measurements.csv` for all 50 measurements and `development.png` for four developmental ages. This illustrative run generates one individual's fields using the seeded developmental genotype population. The full experiment calculates acquisition noise across the entire population.

## Reproduce the manuscript

```sh
python scripts/paper_pipeline.py --workers 6
```

Allow at least 10 GB of free working space in addition to the environment. A clean six-worker run on arm64 macOS took 1 hour 42 minutes and used 6.7 GiB for generated study outputs. Runtime varies with hardware. The command generates the benchmark, 20 developmental populations, random panels, Dv experiments and spatial-resolution analyses, then writes and validates 13 tables and renders seven scientific figures. Rerun the same command to resume. Generated data stay under `build/`. The reaction schematic and conceptual assay illustration are author artwork.

After a run, validate or plot independently:

```sh
python scripts/validate.py
python scripts/figures.py
```

Find the tables and numerical comparison report in `build/from_seed/paper/` and plots in its `figures/` directory. The [pipeline guide](docs/full_pipeline.md) lists individual stages. The [reference guide](reference/README.md) documents the independent numerical baseline and tolerances.

## Repository guide

| To find | Go to |
|---|---|
| Data figures and captions | [figures/](figures/) |
| The 50 assays and their definitions | [definitions/](definitions/) |
| Study parameters and random seeds | [configs/](configs/) |
| Population genetics, molecular fields and assays | [simulator/](simulator/) |
| Developmental time series and mapping | [pipeline/](pipeline/) |
| Benchmark, panel, intervention and coarse-acquisition analyses | [workflows/](workflows/) |
| Reference values used to reproduce and validate results | [reference/](reference/) |
| Runnable commands and regression tests | [scripts/](scripts/) and [tests/](tests/) |

## Adapt the simulation

Start with the relevant study in `configs/` and its cohort and calibration description in [docs/cohorts_and_calibration.csv](docs/cohorts_and_calibration.csv). Measurement definitions are indexed in `definitions/`; the numerical observers live in `simulator/` and `pipeline/observations.py`. The manuscript workflows enforce their published dimensions and sampling designs. For a different design, use a separate checkout and update the associated configuration checks, observer and analysis together.

## Historical archive

With the historical files mounted under `data/raw/`, `python scripts/paper_pipeline.py --validate-archive` also compares regenerated arrays with those files. To summarize and plot the archive directly, run `python scripts/reproduce.py --archive` followed by `python scripts/figures.py --archive`. Both write under `build/`.

## Data availability

All data analyzed in this study were generated computationally. The simulation code, parameter configurations, random seeds, measurement definitions, and analysis workflows required to regenerate the results are available in our GitHub repository. We also provide reference numerical results to facilitate independent verification.

[Clean-checkout validation record](docs/release_validation.md) · [License](LICENSE)
