# Manuscript and source reconciliation

The working draft is in `manuscript/results_draft_2026-12-11.txt`. Commit `eefcf91` preserves the supplied draft and the original design.

1. **Benchmark family:** the revised analysis uses 49 variable assays among the 50 manuscript measurements, with 999 shared permutations.
2. **Acquisition:** the benchmark, developmental and random-panel studies use the same baseline 37 and ideal 13 assays.
3. **Cohort pairing:** the Results identify the developmental n=250 subsets reused for coarse acquisition and the held-out population as the prediction unit.
4. **Figure numbering:** the draft still cites earlier Figure 2/3/4/5 numbering and placeholders. The supplied artwork is now 1=tissue/model, 2=assay cartoon, 3=distributions, 4=mapping heatmap, 5=LOD/sample size, 6=development, 7=complementarity, 8=coarse acquisition.
5. **Figure 7B:** the text says genotype differences are apparent; the current scatter no longer encodes genotype. Describe removal of shared variation here and cite C/D for detection evidence.
6. **Small wording repairs:** the removal-rate parameter is missing μ in parentheses; “mean V lost detection” should specify the a locus; remove “ADD MORE UNPACKING” and unresolved panel placeholders.
7. **Figure 8 estimands:** B maps one coarse U²V readout; D predicts log parameters from 14 features. Keep this difference explicit after removing panel titles. C uses width5 additive coefficients, not variance components; ≈0 markers are graphical aids centered on actual estimates.
8. **Precision:** developmental LOD arrays were saved as float32 after p-values were calculated at float64 precision. One-permutation differences can arise on recomputation at ties near a null maximum. The new audit checks a float32 rounding envelope and confirms identical endpoint detection decisions; it retains original p-values.
9. **Early ages:** near-equilibrium initialization depends on individual parameters. Early genetic associations need not require spatial pattern formation.
10. **No broad identifiability claim:** the included analysis tests prediction of parameter values with a particular estimator and cohort. It does not identify equations or prove structural identifiability.

The numerical summary command reproduces the paper's central counts and summaries from the collected data. Sources contain wider historical scopes where needed to preserve original calibration, but unsupported exploratory conclusions are not added to this paper.
