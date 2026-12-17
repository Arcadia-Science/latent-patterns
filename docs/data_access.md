# Working with the regenerated data

Run commands from the repository root. The full pipeline writes under `build/from_seed/`; the optional `python scripts/reproduce.py --archive` command writes under `build/`. Keep these two sources explicit when reporting results.

## Paper tables

```python
import pandas as pd
from pathlib import Path

paper = Path('build/from_seed/paper')
recovery = pd.read_csv(paper / 'developmental_recovery.csv')
mean_v = recovery.query("n == 250 and measurement == 'mean_v'")
print(mean_v[['age', 'locus', 'available', 'detected_populations']])
```

The denominator is 20 populations. An unavailable assay-age combination is not a failed detection: check `available` before calculating rates. Nested sample sizes and repeated ages are paired observations.

## All 50 measurements for one developmental population

```python
import numpy as np

import pandas as pd

with np.load('build/from_seed/development_01/measurements.npz') as z:
    values = z['measurements']  # individuals × ages × measurements
    names = z['names']
    times = z['times']
    parameters = z['parameters']

endpoint = pd.DataFrame(values[:, -1, :], columns=names)
```

The array has shape `(1000, 25, 50)`. Ages are 0–120 in steps of five model units. Parameter columns follow the simulator order **a, b, k, mu, Du, Dv**, which differs from the locus display order **a, b, Du, Dv, k, mu**. Definitions and assay categories are in `definitions/`. Do not interpret every measurement as an instantaneous endpoint observable: some are fixed-age, cumulative, lagged, or pulse-response measurements.

## Mapping and subsets

```python
with np.load('build/from_seed/development_01/mapping_n250.npz') as z:
    lod = z['causal_lod']          # ages × measurements × six loci
    adjusted_p = z['causal_adjusted_p']
    available = z['available']
    indices = z['selected_indices']
    detected = (adjusted_p <= 0.05) & available[:, :, None]
```

`indices` selects individuals from the full population. The n=250 cohort used for coarse-graining is this same subset. Genome LOD arrays are marker × age × measurement. The constant 1×1 contrast has an implementation placeholder LOD of zero and p=1; exclude it when summarizing distributions of estimable association evidence.

## Molecular fields

Fields are stored in numbered `.npy` chunks under `development_01/fields/`, with shape individuals × ages × two species × grid rows × grid columns. Species order is U, V. Filenames give the zero-based half-open individual interval. Read a chunk with `np.load(path, mmap_mode='r')` to avoid loading the entire cohort into memory. Inactive grid sites are NaN; the circular mask comes from `simulator/simulate_population.py`.

For the original benchmark, use `build/from_seed/benchmark/extended50_ideal.csv`. It is a different population from developmental replicate 1. Do not substitute it when reproducing replicate-population results.
