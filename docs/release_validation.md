# Publication release validation

The local publication branch is based on `57d54d6`. A separate clone began with tracked files only, with no build directory, historical archive, or tracked symlinks. The checked-in dependency closure installed into a fresh Python 3.12.4 virtual environment on arm64 macOS. The solver and native kernels compiled locally. The first run began at `30de993`; the clone fast-forwarded to `9dd3c78` before coarse acquisition and `7601d9b` before final validation. Each study used its final scientific code for the run. The original checkout supplied the pre-change numerical references before implementation and provided no simulation inputs to this clone.

| Check | Observed result |
|---|---|
| Dependency and file checks | pip reported consistent dependencies. All 56 checksummed release files passed. |
| Demonstration | 15.7 s including first-time font setup. Wrote a 50-measurement CSV and four-age development plot. |
| Full pipeline, six workers | 6,096.11 s from benchmark through figures. Generated study outputs occupied 6.7 GiB, and the virtual environment occupied 274 MiB. |
| Development | 20 populations, 80 calibrated scans, and 20 independent deterministic observer checks completed. |
| Numerical validation | All 13 tables (59,100 rows) and the numerical JSON summary passed. Counts, keys, decisions, p-values and missingness matched exactly. Eleven tables had zero maximum absolute difference. Benchmark mapping differed by at most 1.103 × 10⁻¹¹ and the coarse coefficient table by 1.111 × 10⁻¹⁶. |
| Independent commands | Standalone validation passed. Standalone plotting took 8.16 s. All seven scientific plots were written in PNG, PDF and SVG. |
| Full pipeline restart | 181.4 s. All 24 study checkpoint manifests remained byte-identical, the numerical comparison passed again and all figures rendered. |
| Optional historical regression | A separate temporary checkout received copies of the regenerated checkpoints and historical archive. The 232 archived file digests and all 24 study-level array comparisons passed with the original study tolerances. |
| Regression tests | All 14 tests passed, including missing or damaged inputs, changed reference values, and an archive-independent demo. |

## Selected regenerated results

- The benchmark had 49 variable assays out of 50, 294 estimable measurement–locus pairs, 151 detections and a LOD threshold of 5.1869946770573225. Measurement 48 detected k at LOD 5.236269 and adjusted p = 0.045.
- At sample sizes 100, 250, 500 and 1,000, the mean numbers of recovered loci were 1.101, 1.804, 2.386 and 2.959.
- Five-assay panels recovered 67.8056% of loci. Full panels recovered all six loci in all six populations. Fresh Dv detections across ten populations were 0 for mean U, 0 for green reflectance, 7 for joint mapping and 6 for adjusted reflectance.
- Single-measurement spatial mapping detected b, k, Du and Dv in 20, 20, 0 and 0 populations at native resolution, and 20, 3, 20 and 20 at width 40. With the separate 14-feature prediction panel, held-out Du R² was 0.7394, 0.9334 and 0.4003 at widths 1, 2 and 40. The full parameter prediction table matched the reference.

The independent numerical baseline and tolerances are documented in [reference/README.md](../reference/README.md). Each successful validation recreates the machine-readable per-table comparison at `build/from_seed/paper/table_comparison.json`. Rendering may use the documented fallback font. Numerical comparisons do not require byte-identical figure files.
