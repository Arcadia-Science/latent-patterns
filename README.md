# Pattern QTL: paper reproducibility package

A focused working codebase for the results draft supplied on 11 December 2026. The codebase preserves the observations and original calibration families underlying Figures 1–8, and adds portable commands that recompute the principal numerical results. It does not silently replace historical analyses with newly calibrated ones.

## Quick start

Use Python 3.12 and a C compiler (`cc`) for the simulator check. From this directory:

```sh
python3.12 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/verify.py
.venv/bin/python scripts/reproduce.py
.venv/bin/python scripts/figures.py
```

`reproduce.py` reads local frozen observations/scans, checks calibration decisions and cohort nesting, and writes paper-facing CSVs and `build/paper_numbers.json`. It does not rerun populations or permutations. `figures.py` rebuilds scientific plots from those tables, with configurable fonts; these are reproducible data figures, not copies of manually edited Illustrator artwork.

Two deeper checks are separate:

```sh
.venv/bin/python scripts/smoke_simulator.py
.venv/bin/python scripts/refit_parameters.py
```

The first compiles the frozen C solver, reproduces a saved organism, and exercises all 50 measurement outputs. The second recalculates the 14 features and refits the phenotype-only nested ridge analysis for all eight resolutions, holding out each population in turn. Both write only under `build/`.

## Full from-seed reproduction

```sh
.venv/bin/python scripts/paper_pipeline.py --workers 6
```

This regenerates the original benchmark, all 20 developmental populations, the six random-panel populations, the Dv pilot/confirmation/background experiments, and the coarse-graining and parameter-prediction results. It then rebuilds the paper summaries and scientific plots. All 50 measurements are included. The interface is Python; a local C compiler builds the numerical kernels. No R installation or historical repository is required at runtime.

Runs checkpoint under `build/from_seed/` and resume by repeating the command. See [the full pipeline guide](docs/full_pipeline.md) for dependencies, calibration families, numerical precision, storage and individual-stage commands. Use `python scripts/validation_status.py` for the current validation status; it explicitly distinguishes completed studies from pending ones. The complete run has passed: all 20 developmental populations, the benchmark, random panels, Dv studies, coarse-graining, eight parameter refits, and all 13 manuscript tables. See [the full validation report](docs/full_validation.md).

The quick commands above remain useful when you only want to regenerate summaries and plots from the collected observations. They do not launch expensive simulations.

## What is included

- `definitions/`: frozen 50-measurement definitions, original specification, ordered category IDs and display labels.
- `simulator/`: frozen Python/C genotype, reaction–diffusion and measurement implementations. No compiled binaries are distributed.
- `data/raw/`: benchmark observations; 20 developmental populations and their four nested sample sizes; six independent-effect panel populations; Dv confirmation and intervention observations; the endpoint cohort used for coarse acquisition.
- `evidence/`: original numerical outputs and protocols, kept separate from newly generated results.
- `scripts/`: portable paper-summary, figure and validation entry points.
- `analyses/`: existing coarse-acquisition and parameter-recovery workflows, retained with their original READMEs. Use the new wrappers for a paper-only run; some historical entry points also produce exploratory outputs or write into `evidence/`.
- `provenance/`: SHA-256 collection manifest and original source snapshots. Historical sources are NOT the supported command interface: some retain external paths and dependencies.
- `figures/reference/`: supplied Figures 1–6 and the latest approved Figures 7–8, including editable vector files where available. Fonts are not redistributed.
- `configs/`, `pipeline/` and `workflows/`: frozen configurations and checkpointed from-seed study workflows.

## Important boundaries

The benchmark mapping threshold (5.340611710844237) was calibrated over **78 nonconstant columns out of 79**, from which the paper displays 50. Retaining the extra columns is necessary to reproduce this calibration, not an expansion of manuscript scope. Development uses a different family: genome × 50 measurements × 25 ages. Panel-size curves use panel-specific genome-wide calibration. Dv confirmation, Dv background intervention and coarse acquisition each use their own correction family. See `docs/cohorts_and_calibration.csv`.

The 20 developmental populations and the coarse-acquisition cohort share underlying organisms; the latter uses n=250 subsets. Population sizes are nested, ages repeated, and acquisition conditions paired. These are not independent cohorts or replicates. Architecture-level panel summaries have three architecture draws, with two populations each.

This is a **working reproducibility package**. The paper-scoped from-seed run and numerical comparisons are complete on the current machine. Scientific plot regeneration is separate from the manual Illustrator layouts. See `docs/status.md` and `docs/manuscript_audit.md` for remaining release tasks.

For exploratory work, see [data access examples](docs/data_access.md). `requirements.lock.txt` records the installed dependency closure used for validation.

## Data and release

Raw arrays are present locally and intentionally ignored by Git. Do not accidentally commit the ~0.9 GB data collection. Checksums and source locations are in `provenance/collection_manifest.csv`. Before public release, provide a data archive/DOI and a portable fetch command; no remote archive has been created. Original absolute paths in the provenance ledger are audit records, not runtime dependencies of the new scripts.

The manuscript draft is copied verbatim. No scientific conclusions or supplied artwork were overwritten. Repository-wide license, author list, citation metadata and public archival destination require author decisions.
