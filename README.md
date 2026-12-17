# Latent Patterns

Code and figures for *What makes a biological measurement informative?* The study simulates reaction–diffusion development in F2 populations and asks how the choice of assay, developmental age, and spatial resolution affects genetic discovery.

## Reproduce the paper

[Install the environment and run the demonstration](docs/SETUP.md). The demo follows one developing individual and produces a table of all 50 measurements. With the environment active, regenerate the populations, analyses, tables, and seven scientific figures from seeds:

```sh
python scripts/paper_pipeline.py --workers 6
```

A clean six-worker run on arm64 macOS took 1 hour 42 minutes. Allow at least 10 GB of free working space. Generated tables and plots are under `build/from_seed/paper/`. [Validation results](docs/release_validation.md)

## Explore the analyses

| Reader question | Starting point |
|---|---|
| Which code and simulated population produced this figure? | [Figure and analysis guide](figures/README.md) |
| What does each of the 50 measurements represent? | [Measurement definitions](definitions/measurement_definitions.csv) |
| How were populations sampled and associations calibrated? | [Cohorts and calibration](docs/cohorts_and_calibration.csv) |
| How do I read the arrays or rerun one study? | [Generated data](docs/data_access.md) · [Pipeline stages](docs/full_pipeline.md) |
| Which numerical results are checked? | [Reference tables and tolerances](reference/README.md) |

## Adapt the simulation

Start with the relevant study in `configs/` and its cohort and calibration description in [docs/cohorts_and_calibration.csv](docs/cohorts_and_calibration.csv). Measurement definitions are indexed in `definitions/`; the numerical observers live in `simulator/` and `pipeline/observations.py`. The manuscript workflows enforce their published dimensions and sampling designs. For a different design, use a separate checkout and update the associated configuration checks, observer and analysis together.

## Data availability

All data analyzed in this study were generated computationally. The simulation code, parameter configurations, random seeds, measurement definitions, and analysis workflows required to regenerate the results are available in our GitHub repository. We also provide reference numerical results to facilitate independent verification.

[Clean-checkout validation record](docs/release_validation.md) · [License](LICENSE)
