# k: molecular averaging and assay specificity

Remeasures saved age-120 fields from the 20 C2/E1 populations using their original n=250 subsets. No new development simulations, populations, or architectures. The historical ideal/limited panel fingerprint is retained separately from the new resolution/saturation ablation.

## Reproduce

From the repository root, install the repository requirements and this workflow's optional `pandas==2.2.3` dependency (`pip install -r analyses/k_measurement/requirements.txt`). Raw files are already materialized in this local repository. On a fresh checkout:

```sh
python scripts/materialize_data.py --source /path/to/original/outputs --study extended-panel-validation
```

Then run:

```sh
python analyses/k_measurement/run.py --out build/k-measurement-mechanism --workers 2
MPLCONFIGDIR=build/mpl python analyses/k_measurement/render.py --data build/k-measurement-mechanism --out build/k-measurement-figures
python scripts/build_database.py
```

To render from the checked-in results without mapping again, omit `--data`.

Inputs: `population_XX.npz`, `endpoint_fields_XX.npz`, `mapping_XX_n250.npz` in `data/raw/extended-panel-validation/populations`. Exact input hashes are in `provenance/k-measurement-mechanism/input_manifest.csv`. The original implementation is archived there too. The portable scripts use repository-relative inputs, explicit output directories, and do not import historical simulation code.

## Evidence and calibration

- `evidence/k-measurement-mechanism/`: protocol, results, summaries, organism-level balance/decomposition tables, per-population mapping decisions, numerical checks.
- `figures/k-measurement-mechanism/`: editable PDF/SVG and PNG figures.
- `data/derived/k-measurement-mechanism/populations/`: local arrays containing observed genome-wide LOD scores and permutation maxima; ignored by Git and reproducible above.

Resolution widths: 1, 2, 4, 5, 8, 10, 20, 40 native pixels. Area-weighted tissue summaries. Additional native and locally saturated reaction reporters make 10 outcomes. 999 shared permutations, genome x10 maximum, p<=0.05; this family is NOT the original E1 genome x63 family. Same organisms and architecture; do not count this as independent validation or compare historical/new counts as an isolated noise experiment. Twenty populations give limited precision; pointwise Wilson intervals accompany summary counts. The grid origin is fixed. Saturation is isolated from resolution and noise. No new noise-only analysis was performed.

Balance residuals indicate near balance of mean V, not a stationary spatial field. Identities are checked algebraically and marker LODs against direct least squares. Parameter sensitivity is distinct from the exact discovery counts, which depend on genetic background and calibration.

## Addendum 1: coefficient decomposition, grid offsets, pattern spacing

Specified in `evidence/k-measurement-mechanism/PROTOCOL_ADDENDUM_1.txt` (committed before computation); results in `RESULTS_ADDENDUM_1.txt`. Uses the same raw inputs plus the checked-in `decomposition.csv` and `mapping.csv`; no simulations.

```sh
python analyses/k_measurement/extend.py --out build/k-measurement-addendum --workers 4
cp build/k-measurement-addendum/* evidence/k-measurement-mechanism/
MPLCONFIGDIR=build/mpl python analyses/k_measurement/render_extension.py --figures figures/k-measurement-mechanism
```

`extend.py` writes the per-population tables and `addendum_validation.json` and asserts the coefficient identity, the grid-origin reproduction of the main sweep, and the genome-only p values. `render_extension.py` writes the summary CSVs and the three figures. The grid-offset family is genome-wide per acquisition (the main sweep's genome-only p values), not genome x10.

## Addendum 2: pattern readout and k masking

Specified in `PROTOCOL_ADDENDUM_2.txt` (committed before computation); results in `RESULTS_ADDENDUM_2.txt`. Needs the Addendum 1 `spacing.csv`.

```sh
python analyses/k_measurement/pattern_readout.py --out build/k-pattern-readout --workers 4
cp build/k-pattern-readout/* evidence/k-measurement-mechanism/
MPLCONFIGDIR=build/mpl python analyses/k_measurement/render_pattern_readout.py --figures figures/k-measurement-mechanism
```

## Query while writing

After rebuilding the database:

```sql
SELECT measurement,locus,recovered,populations
FROM recovery
WHERE family='K_resolution_genome_x10' AND locus IN ('k','Du','Dv')
ORDER BY measurement,locus;
```

Every evidence CSV is also imported through `table_catalog`. Find the tables with:

```sql
SELECT table_name,source,rows FROM table_catalog
WHERE source LIKE 'evidence/k-measurement-mechanism/%';
```

For example `evidence__k_measurement_mechanism__decomposition` contains per-organism signed variance and covariance contributions. `population` is replicate number 1–20 (seed=2027100700+population), and `individual_index` is the zero-based original population row. The harmonized `discovery` table uses full seeds and labels the analysis `retrospective_acquisition_ablation`.
