# Paper-scoped from-seed pipeline

## One command

After creating the Python 3.12 environment and installing `requirements.txt`:

```sh
.venv/bin/python scripts/paper_pipeline.py --workers 6
```

This command runs the benchmark, developmental cohort, random-panel experiment, Dv case study, coarse-graining case study, numerical summaries, comparison of all 13 manuscript tables, and scientific plots. No R installation is used. A local C compiler builds the numerical kernels; the orchestration and analysis interface is Python.

Outputs remain under `build/from_seed/`, separate from the archived reference results and approved Illustrator artwork. Repeating the command reuses intact completed stages. When upgrading a December 11 checkout, move the previous `build/from_seed/benchmark` and `build/from_seed/panels` directories aside before regenerating those two studies. Do not run two pipeline processes against the same output directories concurrently.

## Dependency graph

| Study | Generated inputs | Downstream use |
|---|---|---|
| Original benchmark | Seed 20260929; 1,000 F2 genotypes, parameters, four-stop molecular fields, dense CV history and pulse continuations | Benchmark distributions, mapping, example images |
| Development | 20 seeded populations of 1,000; 25 ages; 50 measurements | Four nested-size genome scans; n=250 endpoints feed coarse-graining |
| Random panels | Three seeded independent-effect architecture draws × two populations; n=250; full ideal/limited measurement arrays | 200 random orderings; 18 panel sizes; per-panel genome-wide calibration |
| Dv | Regenerated first panel population supplies the fitted adjustment; 10 fresh confirmation populations; 20 paired background sets | Primary four-test confirmation and 16-condition background calibration |
| Coarse-graining | Newly regenerated developmental endpoints and seeded n=250 subsets | Eight block widths; ten-outcome correction family; coefficient decomposition; nested parameter prediction |

The original architecture RNG consumes draws for four families. The new adapter retains that exact stream to recover the three independent-effect architectures used in the paper, but does not simulate or analyze the omitted families.

## Run individual studies

```sh
.venv/bin/python scripts/paper_pipeline.py --stage benchmark
.venv/bin/python scripts/paper_pipeline.py --stage development
.venv/bin/python scripts/paper_pipeline.py --stage panels
.venv/bin/python scripts/paper_pipeline.py --stage dv
.venv/bin/python scripts/paper_pipeline.py --stage coarse
.venv/bin/python scripts/paper_pipeline.py --stage summaries
.venv/bin/python scripts/paper_pipeline.py --stage figures
```

Dv requires the regenerated panel pilot. Coarse-graining requires all developmental populations. Summaries require all studies; figures require the summaries. Commands fail clearly when a dependency is missing. Stages do not substitute archived arrays for missing regenerated inputs.

For a developmental subset, use `scripts/development_cohort.py --start 2 --end 5 --workers 6`. The detailed within-population stages and checkpoints are described in `from_seed.md`.

## Calibration and numerical paths

- Benchmark: use all 50 manuscript measurements; 49 vary. For each shared permutation take the maximum over those 49 genome-wide maxima. The archive retains individual maxima, allowing the archived-data path to make the same selection by measurement name. Its added assays start from the original float64 endpoint, whereas its baseline images use float32 fields. Dense history is a separately sampled numerical trajectory, as in the original workflow.
- Development: each sample size uses a genome × measurement × age maximum, with its own seeded 999 permutations. Samples are nested, and the whole-population acquisition stream precedes subsampling.
- Random panels: each panel uses the baseline 37 plus ideal 13 acquisition menu and its own genome-wide calibration. Within each population, center and standardize each measurement (SD below 1e-10 gives a zero column). For each distinct subset, retain singular values greater than 1e-8 times its own largest singular value. Reuse that subspace under row permutation. This handles nearly collinear ideal readouts without assuming that truncated subspaces are nested. The 200 shared orderings are Monte Carlo draws. To regenerate the compact reference counts directly from archived observations, run `python scripts/calibrate_ideal_panels.py`. It stores the number of permutation maxima at least as large as each causal-marker score in `evidence/panels/ideal/`; adjusted p = (1 + count) / 1000.
- Dv: genome × four primary tests in confirmation; genome × four background scales × four tests in the paired intervention. Noise-sensitivity add-ons are excluded from this runner.
- Coarse-graining: genome × ten outcomes, including the two reaction-activity outcomes required to preserve the historical family. Mapping of omitted terms, grid offsets and spectral spacing are not launched. The coefficient decomposition and phenotype-only parameter predictor are included.

Direct regression checks accompany mapping. Reference comparisons happen after regeneration; reference values never set seeds, selected individuals, fitted coefficients or thresholds. Numerical tolerances and observed discrepancies are written into each study's validation report. The Dv and panel experiments preserve their historical positivity-retry numerical adapter at the original kinetics; no alternative kinetics are fit here.

## Outputs

- `build/from_seed/benchmark/`: regenerated observations, images and calibrated scan.
- `build/from_seed/development_01/` … `development_20/`: fields, measurements, scans, checkpoints and validation.
- `build/from_seed/panels/`: regenerated populations, orderings and panel-specific scans.
- `build/from_seed/dv/`: pilot fit, fresh populations, paired interventions and recovery table.
- `build/from_seed/coarse/`: per-population acquisition, mapping and coefficient results; population-held-out parameter predictions.
- `build/from_seed/paper/`: manuscript-facing CSV summaries and `paper_numbers.json`.
- `build/from_seed/paper/figures/`: PNG, SVG and PDF scientific plots. Figure 2 remains author-created conceptual artwork.

The generated scientific figures preserve the analysis but are not promised to reproduce manual Illustrator typography/layout edits exactly. Original artwork stays in `figures/reference/`.

The completed local validation is documented in [full_validation.md](full_validation.md). Use `scripts/validation_status.py --require-complete` to check that every study has a passing validation report.

## Storage and release boundaries

The developmental run retains approximately 7 GB of molecular trajectories across 20 populations. Allow additional space for observations, calibrated scans, figures and temporary arrays; 10 GB free is a practical minimum for these generated outputs, in addition to the frozen archive and software environment. Per-population checkpoints make interrupted runs resumable. This estimate is not an automatic deletion policy: generated fields are retained for reuse.

Source code/configuration hashes and output checksums protect checkpoints from silent reuse after changes. Licensing, citation metadata, public data hosting/downloads, clean-machine installation and cross-platform validation remain release tasks; they are separate from numerical reproduction on the current machine.
