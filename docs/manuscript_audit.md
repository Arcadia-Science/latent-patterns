# Manuscript and source reconciliation

The supplied text is preserved in `manuscript/results_draft_2026-12-11.txt`. These are recommendations, not silent edits.

1. **Benchmark family:** the threshold 5.34 is correct, but its search family is 78 nonconstant columns (79 supplied), not only the 50 displayed measurements. State the full family in Methods. A new 50-only calibration would be a new analysis requiring updates to numbers and figures.
2. **Acquisition scenario:** the benchmark/development figures use ideal extensions, whereas Figure 7A uses limited acquisition for the 13 extensions. State this at the panel transition; do not present it as the same acquisition comparison.
3. **Cohort overlap:** developmental replicates and coarse acquisition reuse C2/E1 organisms; the n250 subsets are paired. Do not count these as independent validations.
4. **Figure numbering:** the draft still cites earlier Figure 2/3/4/5 numbering and placeholders. The supplied artwork is now 1=tissue/model, 2=assay cartoon, 3=distributions, 4=mapping heatmap, 5=LOD/sample size, 6=development, 7=complementarity, 8=coarse acquisition.
5. **Figure 7B:** the text says genotype differences are apparent; the current scatter no longer encodes genotype. Describe removal of shared variation here and cite C/D for detection evidence.
6. **Small wording repairs:** the removal-rate parameter is missing μ in parentheses; “mean V lost detection” should specify the a locus; remove “ADD MORE UNPACKING” and unresolved panel placeholders.
7. **Figure 8 estimands:** B maps one coarse U²V readout; D predicts log parameters from 14 features. Keep this difference explicit after removing panel titles. C uses width5 additive coefficients, not variance components; ≈0 markers are graphical aids centered on actual estimates.
8. **Precision:** developmental LOD arrays were saved as float32 after p-values were calculated at float64 precision. One-permutation differences can arise on recomputation at ties near a null maximum. The new audit checks a float32 rounding envelope and confirms identical endpoint detection decisions; it retains original p-values.
9. **Early ages:** near-equilibrium initialization depends on individual parameters. Early genetic associations need not require spatial pattern formation.
10. **No broad identifiability claim:** the included analysis tests prediction of parameter values with a particular estimator and cohort. It does not identify equations or prove structural identifiability.

The numerical summary command reproduces the paper's central counts and summaries from the collected data. Sources contain wider historical scopes where needed to preserve original calibration, but unsupported exploratory conclusions are not added to this paper.
