# From-seed developmental population

Python is the sole supported implementation. The frozen simulator and observation code remain the scientific source of truth; `pipeline/` connects them without historical workspace paths.

## Run

After installing the pinned requirements in a Python 3.12 environment, from the repository:

```sh
.venv/bin/python scripts/from_seed.py --workers 4
```

The default configuration is `configs/development_population_01.json`. Outputs go to `build/from_seed/development_01/`. Paths are resolved relative to the script, so invoking the script by absolute path also works from another directory.

The run generates 1,000 F2 individuals, all 25 developmental ages, all 50 measurements including pulse branches, and calibrated genome scans at nested sample sizes 100, 250, 500 and 1,000. Each scan uses 999 permutations with one maximum over markers × available, nonconstant measurements × ages. The final stage compares the regenerated values with the archived first population.

Version 1 supports the frozen developmental protocol. Configuration values are documented and checked; this is not yet a general arbitrary-architecture interface. A different population can be configured by changing its population number and the corresponding population/subsampling/permutation seeds consistently. Only population 1 is certified by this initial validation.

## Stages and restart

Stages can be invoked separately:

```sh
.venv/bin/python scripts/from_seed.py --stage genetics
.venv/bin/python scripts/from_seed.py --stage simulate
.venv/bin/python scripts/from_seed.py --stage measure
.venv/bin/python scripts/from_seed.py --stage map --n 250
.venv/bin/python scripts/from_seed.py --stage summarize
.venv/bin/python scripts/from_seed.py --stage validate
```

`simulate` creates genetics if needed; `measure` completes simulation if needed. Mapping requires completed measurements. Summaries and validation require all four scans. Without `--n`, mapping runs all four sizes.

Re-run the same command to resume. Development and extension measurements checkpoint every 20 individuals; permutations checkpoint every 25 draws. Each completed artifact has a SHA-256 checksum in `stages.json`. A modified checkpoint raises an error rather than being silently accepted. Atomic writes prevent an interrupted partial file being mistaken for a completed stage. Use only one pipeline process per output directory.

`run_identity.json` records configuration, source hashes and NumPy version. Changed scientific source or configuration requires a fresh `--out` directory. Compiler/platform details are recorded in `environment.json`. Compiled libraries are built locally under the output directory, never distributed as source assets.

## Separation of generation and validation

Generation and mapping read only configuration and code, not archived observations, genotypes, selected indices, fitted results or thresholds. Archived data are loaded only by the final validation stage. In particular, the n=250 sample is regenerated from its original seed; the remaining individuals are shuffled by a separate deterministic stream to form the nested order.

The implementation computes measurements for the whole 1,000-organism population before taking subsamples. This preserves the original acquisition-noise stream. The same draws are used at each age. Fixed-age measurements are unavailable before their specified age; cumulative and windowed readouts follow the frozen rules. Missing measurements remain NaN, and constant measurements contribute no test statistic.

Permutation order is seeded independently for each sample size. Full-precision LOD values determine adjusted p-values; genome-wide arrays are stored as float32 to match the archive. Causal markers are used only to extract validation results after the genome-wide scan, never to choose scan columns or calibration thresholds.

## Output and scope

- `genetics.npz`: generated genotypes, molecular parameters, expression drivers and nested ordering.
- `fields/`: molecular trajectories, retained in chunks for reuse.
- `extensions/`: 13 ideal extension measurements at every age.
- `measurements.npz`: 1,000 × 25 × 50 measurement array plus IDs/times/order.
- `mapping_n*.npz`: all marker scores, permutation maxima and causal-locus summaries.
- `summary.csv`, `recovery.png`, `recovery.svg`: population-level results and a diagnostic plot; these are not the 20-population paper figure.
- `validation.json`: comparisons and explicit numerical tolerances against frozen evidence.

The initial slice does not regenerate the benchmark population, panel-size bank, Dv interventions, or the entire coarse-acquisition cohort. Their collected-data reproduction commands remain available. A full clean-install test and public archival download mechanism are separate release tasks.

## Checkpoint tests

From the repository root:

```sh
.venv/bin/python -m unittest discover -s tests -v
```

See [the first-population validation report](from_seed_validation.md) for numerical comparisons and measured runtime.
