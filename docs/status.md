# Reproducibility status

## Implemented and exercised

- Paper-specific scope, source provenance, and cohort/calibration ledger.
- Complete Python/C genotype, developmental and 50-measurement implementations.
- One-command from-seed pipeline with explicit seeds, checkpoints and archived comparisons.
- Benchmark calibrated over the 49 variable manuscript assays and checked against the corresponding archived permutation maxima.
- Figure 7A uses the ideal-acquisition measurements from six independent-effect populations. Per-panel SVD controls rank during the observed and permuted scans.
- Dv pilot adjustment refitted; ten fresh confirmation populations and twenty paired background sets regenerated and validated.
- All 20 developmental populations regenerated and validated, including 50 measurements at 25 ages and all four nested-size calibrated scans.
- Coarse-graining and all eight population-held-out parameter refits passed using regenerated fields from all 20 populations.
- Archived-data summaries still reproduce the manuscript numbers after the new workflow integration.
- All 13 regenerated manuscript tables match the archived-data reproduction.
- Four checkpoint-integrity tests and two calibration tests pass; completed-study resume checks and relocated-code checks also pass.

## Remaining before public release

1. Reconcile reproducible data figures with final Illustrator artwork; conceptual Figure 2 remains author-created.
2. Archive the large data and provide a DOI/download command. The raw collection is currently local and Git-ignored.
3. Validate installation in a clean environment and on another platform. `requirements.lock.txt` records the dependency versions used locally; it is not a cross-platform certification.
4. Decide licensing, authorship and citation metadata before public distribution.

Python is the supported interface; no R package is required. The paper command does not run polygenic optimization, equation-recovery searches, reference atlases, Bayesian selection, or broader architecture comparisons.
