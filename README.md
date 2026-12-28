# What makes a biological measurement informative?

This repository contains the simulation and analysis code for *What makes a biological measurement informative?* We simulate reaction–diffusion patterns in F2 populations with known causal loci, then ask how assay choice, developmental timing, sample size, and spatial resolution affect which loci can be detected. The study also tests how well spatial measurements predict the underlying model parameters in held-out populations.

## Installation

Install Conda and a C compiler available as `cc` (on macOS, the Xcode Command Line Tools provide one). Clone the repository, create the environment, and check the release files:

```sh
git clone https://github.com/Arcadia-Science/latent-patterns.git
cd latent-patterns
conda env create --file envs/dev.yml
conda activate latent-patterns
python scripts/verify.py
```

Conda installs Python 3.12.4 and pip. Pip installs the scientific and plotting packages from the [release dependency lock](requirements.lock.txt). An alternative virtual-environment installation is in the [setup guide](docs/SETUP.md).

## Data

All study data are simulated. The [study configurations](configs/) specify the sampling designs and random seeds, and the [measurement definitions](definitions/measurement_definitions.csv) describe the 50 assays. The pipeline generates genotypes, molecular fields, measurement arrays, and genome scans locally. The repository includes compact [reference results](reference/) for independent comparison. See the [data guide](docs/data_access.md) for array layouts and examples.

## Repository structure

| Directory | Contents |
|---|---|
| [envs/](envs/) | Conda environment specification |
| [configs/](configs/) and [definitions/](definitions/) | Study designs, seeds, and assay definitions |
| [simulator/](simulator/) and [pipeline/](pipeline/) | Population genetics, molecular development, and measurement code |
| [workflows/](workflows/) and [scripts/](scripts/) | Study analyses and command-line entry points |
| [figures/](figures/) | Manuscript figures and a panel-by-panel guide to source code |
| [reference/](reference/) and [evidence/](evidence/) | Expected manuscript results and historical comparison data |
| [tests/](tests/) and [docs/](docs/) | Regression tests, reproduction instructions, and validation records |

## Reproducing the analyses

From the repository root, try one individual to see how a simulated tissue becomes 50 measurements:

```sh
python scripts/smoke_simulator.py
```

Open `build/simulator_smoke/development.png` to see the pattern at four ages and `build/simulator_smoke/measurements.csv` to inspect the measurements. To reproduce the complete study, run:

```sh
python scripts/paper_pipeline.py --workers 6
```

| Stage, in execution order | Manuscript output |
|---|---|
| `benchmark` | Tissue diversity, assay distributions, and calibrated locus associations (Figures 1, 3, 4, and 5A) |
| `development` | Sample-size and developmental effects across 20 populations (Figures 5B–C and 6) |
| `panels` | Locus recovery as random measurement panels grow (Figure 7A) |
| `dv` | Pilot adjustment, fresh-population confirmation, and paired intervention (Figure 7B–D) |
| `coarse` | Spatial-resolution mapping, coefficient decomposition, and parameter prediction (Figure 8B–D). Figure 8A uses a benchmark tissue. |
| `summaries`, `validation`, `figures` | Manuscript tables, numerical comparison report, and seven scientific figures |

## Running selected stages

For example, regenerate the random panels before the Dv study, which uses the first panel population to fit its adjustment:

```sh
python scripts/paper_pipeline.py --stage panels --workers 6
python scripts/paper_pipeline.py --stage dv --workers 6
```

Rerunning the full command reuses verified checkpoints. The [pipeline guide](docs/full_pipeline.md) gives the dependencies for each stage, and the [cohort guide](docs/cohorts_and_calibration.csv) identifies each study’s sampling design and multiple-testing correction.

## Results

The pipeline writes 13 manuscript tables and `paper_numbers.json` under `build/from_seed/paper/`. Its `figures/` subdirectory contains Figures 1 and 3–8 in PDF, PNG, and SVG. Figure 2 and the reaction schematic in Figure 1 are author artwork. After a full run, use `python scripts/validate.py` to compare the results with the frozen references or `python scripts/figures.py` to redraw the plots. [Figure and analysis guide](figures/README.md)

## Compute specifications

The workflow runs on CPU. A six-worker reproduction on arm64 macOS with Python 3.12.4 took 1 hour 42 minutes and used 6.7 GiB for generated study outputs. Allow at least 10 GB free in addition to the environment. [Validation record](docs/release_validation.md)

## License and contributing

The code is distributed under the [MIT License](LICENSE). For questions or feedback, [open an issue](https://github.com/Arcadia-Science/latent-patterns/issues). Contributions follow [Arcadia Science’s guide to recognizing software contributions](https://github.com/Arcadia-Science/arcadia-software-handbook/blob/main/guides-and-standards/guide-credit-for-contributions.md).
