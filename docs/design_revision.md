# Revised manuscript analyses, 14 December 2026

The baseline is commit `eefcf91`. Current publication data figures are in [figures/current](../figures/current/). The archived observations can also be used to rebuild the complete curves.

| Experiment | December 11 baseline | Revised result |
|---|---|---|
| Endpoint benchmark | 78 variable columns, threshold 5.34061 | 49 variable Table 1 assays, threshold 5.18699 |
| Figure 7A, five measurements | 68.0% recovery | 67.8% recovery |
| Figure 7A, all 50 measurements | 97.2% recovery | 100.0% recovery |
| Figure 8B–D | 20 developmental n=250 subsets | Same paired fields, mapping and prediction analyses |

## Benchmark

We selected each displayed assay by name and took the maximum over its genome-wide null scores within each shared permutation. The pulse-induced mean U response crossed the threshold for k (adjusted p from 0.061 to 0.045). This accounts for the change from six to seven measurements detecting k. Of the 300 displayed measurement–locus pairs, 294 have estimable LOD scores. The regenerated benchmark matched the archive-derived adjusted p-values exactly.

## Figure 7A

The six population scans used the original markers, 200 orderings, 18 sizes and 999 permutations with the 37 baseline and 13 ideal extension assays. A panel-specific thin SVD chooses its rank directly after standardization. It retains the existing direct-fit criterion (singular value greater than 1e-8 times the panel maximum). The former incremental rank estimate disagreed with that criterion for near-dependent ideal readouts. The same retained subspace is used for observed scores and row-permuted measurements. The 200 orderings contain 3,236 distinct subsets across all sizes. Full-panel ranks across the six populations were 44, 44, 44, 44, 45, 44 in architecture/replicate order. Sampled joint LOD scores for the observed data and the first permutation matched direct fits to within 4.6e-09 LOD units.

At size five the architecture-specific mean recoveries ranged from 65.0% to 71.8%. The full panel recovered all six loci in each of the six populations. The Dᵥ confirmation and intervention use mean U and green reflectance, which are identical under both acquisition settings.

`scripts/calibrate_ideal_panels.py` recalibrates directly from archived populations and writes compact exceedance counts and ranks to `evidence/panels/ideal/`. The from-seed panel stage regenerates the populations and checks ranks and counts against those files. The original limited-acquisition curves are retained under `data/raw/panels/` and `evidence/panels/family_curves.csv`.

## Figure 8

All 20 developmental n=250 individual-index arrays match the corresponding acquisition subsets, including their order. Each organism contributes the same endpoint field at all eight widths. The predictor holds out one entire population at a time.

## Verification

In the recorded Python 3.12 environment, the regenerated benchmark matched all archive-derived causal p-values. Across the six regenerated panel populations, all ranks and causal-marker permutation exceedance counts matched the archived-observation recalculation exactly. Both paths rendered the data figures and agreed on all 13 manuscript tables. The development, Dᵥ and coarse-acquisition studies used their existing validated outputs. See the [benchmark](../provenance/design_revision/benchmark.json), [panel](../provenance/design_revision/panels.json) and [table](../provenance/design_revision/table_comparison.json) reports.
