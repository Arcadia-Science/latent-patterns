# From-seed validation

The December 11 report below describes the archived baseline at commit `eefcf91`. For the current benchmark and Figure 7A see [the revised design validation](design_revision.md).

## Baseline run, 11 December 2026

The manuscript-scoped Python/C workflow completed on the local Python 3.12 environment. It regenerated inputs and recalculated analyses before comparing them with archived evidence.

| Study | Scope | Result |
|---|---|---|
| Original benchmark | 1,000 individuals; all 50 displayed measurements; original 78-column correction family | Passed |
| Development | 20 × 1,000 individuals; 50 measurements × 25 ages; four nested sample sizes; 999 permutations per size | All 20 passed |
| Random panels | Three architecture draws × two n=250 populations; 200 orderings; 18 panel sizes | All six populations and curves passed |
| Dv | Pilot adjustment refitted; 10 fresh confirmation populations; 20 paired background sets | Passed |
| Coarse-graining | Regenerated n=250 endpoints from all 20 developmental populations; eight resolutions; mapping and coefficient decomposition | Passed |
| Parameter prediction | 5,000 organisms; eight nested population-held-out refits | All eight passed |
| Manuscript tables | Archived-data versus regenerated-data reproduction | All 13 passed |

The study reports contain **1051 comparisons**. The largest absolute discrepancy reported across them was **1.19e-07**, within the declared numerical tolerances. Genotype, parameter and detection checks are recorded separately from floating-point score comparisons. This establishes numerical reproduction of the archived analyses; it is not independent empirical validation of the model or its biological assumptions.

Detailed machine-readable reports are in `provenance/full_pipeline_validation/`. The original first-population report remains in `docs/from_seed_validation.md`.

Additional checks passed: four checkpoint-integrity tests; unchanged stage records when rerunning completed benchmark/panel/Dv studies; and relocated-code execution of the archived summary pipeline and fresh 50-measurement simulator check. The relocation check reused data from the new repository and the installed Python environment, so it is not a clean-machine installation test.

The full pipeline preserves the original seeds, sample nesting, paired interventions, numerical precision paths and distinct permutation correction families. It does not substitute newly chosen calibrations or expand the paper's scientific scope.

Public data hosting, licensing/citation decisions, clean-machine installation, cross-platform numerical validation and final Illustrator-layout reconciliation remain release work.
