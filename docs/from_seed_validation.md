# First from-seed validation — 11 December 2026

The first developmental replicate population was generated from seed 2027100701 using only local configuration and source code. No saved molecular observations, selected individuals, mapping scores or thresholds were inputs to generation. The frozen archive was opened afterward for validation.

| Component | Extent | Comparison with archive |
|---|---|---|
| F2 genotypes and molecular parameters | 1,000 individuals; 1,000 markers; six parameters | Exact |
| Nested sample ordering | n = 100, 250, 500, 1,000 | Exact |
| Molecular endpoint fields | Both species, all 1,020 tissue sites | Exact |
| Measurement panel | 1,000 × 25 ages × 50 measurements, including unavailable-value masks | Exact |
| Genome-wide LOD arrays | Four sample sizes, all markers, measurements and ages | Exact |
| Permutation maxima | 999 permutations per sample size | Exact |
| Adjusted p-values and detection decisions | All causal-locus readouts at four sample sizes | Exact |
| Ported ideal extension observer versus frozen panel observer | One endpoint, all 13 extensions | Largest difference 4.44 × 10⁻¹⁵ |

The mapping implementation also checks six test statistics against direct ordinary least-squares fits at each sample size. There were 35 archived-data comparison checks. These are reproducibility checks, not new independent biological validation.

Scientific stages took approximately 234 seconds on this machine with six simulation workers and one BLAS thread; this excludes initial plotting/font-cache setup and final comparisons. Output occupied approximately 348 MB, including retained molecular trajectories. Timing is machine-specific and should not be treated as a portable runtime guarantee.

The checkpoint tests confirm acceptance of intact completed stages and rejection of missing or modified files. A full second invocation from outside the repository checks resumability without recomputing completed scientific stages.

A shape-indexing error in the new endpoint-field validator was corrected after the first computation. The simulation, measurement and mapping functions were unchanged; an AST comparison and migration record are retained with the local run. The report records explicit comparison tolerances, even though archived scientific arrays matched exactly on this system. Cross-platform bitwise identity has not been tested.

Persistent evidence: `provenance/from_seed_validation_2026-12-11.json`. Run outputs: `build/from_seed/development_01/`. The remaining 19 developmental populations and the other study designs are not yet certified by this pipeline.
