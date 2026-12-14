# Coarse-graining, QTL discovery, and parameter recovery

This analysis pairs the completed `k_measurement` QTL sweep with a new inverse
analysis of the same 5,000 organisms. It asks how spatial block averaging changes
(1) discovery of the six causal loci and (2) recovery of the six organism-level
parameters `a,b,k,mu,Du,Dv`.

No development is rerun. For each of 20 populations, the original n=250 mapping
subset, endpoint U/V fields, true parameters, and causal-marker genotypes are
loaded from `data/raw/extended-panel-validation/populations`.

At block widths 1, 2, 4, 5, 8, 10, 20, and 40 native pixels, a fixed 14-feature
endpoint panel is calculated from the block-averaged U/V fields: weighted means,
CVs, skewnesses, one-block spatial correlations, U/V correlation, fractions above
the organism mean, mean U2V, covariance UV, and covariance U2 with V. Undefined
shape features at a single-block resolution are set to their mathematical
no-variation value (zero), not treated as observed shape.

Parameter predictions use nested leave-one-population-out ridge regression. The
outer held-out population supplies every reported prediction; ridge strength is
chosen using population-grouped folds among the other 19 populations. Three
models are kept separate: phenotype only, causal genotype only, and phenotype
plus causal genotype. Genotype is not credited to the primary phenotype-only
recovery curve.

QTL results are reused from the existing 999-permutation genome-by-10-outcome
family in `evidence/k-measurement-mechanism/recovery_summary.csv`; they are not
recalibrated or combined with the inverse models.

Run from the repository root:

```sh
.venv/bin/python analyses/coarse_graining/run.py
```

Outputs are written to `evidence/coarse-graining/` and
`figures/coarse-graining/`.

This is one architecture and one endpoint-summary panel. Cross-validation tests
new populations from the same architecture, not transfer to new architectures.
The empirical sensitivity spectrum is a standardized linear diagnostic, not a
proof of structural identifiability. Endpoint data cannot identify the common
kinetic time scale even if predictive correlations are high.

