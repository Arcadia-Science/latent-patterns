"""Compare paper tables rebuilt from archived data and regenerated simulations."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
ARCHIVED = ROOT / 'build'
GENERATED = ARCHIVED / 'from_seed/paper'
TABLES = [
    'benchmark_mapping', 'coarse_coefficients', 'coarse_recovery',
    'developmental_recovery', 'dv_background', 'dv_background_summary',
    'dv_fresh', 'measurement_recovery', 'panel_curves',
    'panel_population_curves', 'parameter_prediction',
    'replicate_endpoint_counts', 'replicate_endpoint_lod',
]
checks = {}
for name in TABLES:
    old = pd.read_csv(ARCHIVED / f'{name}.csv')
    new = pd.read_csv(GENERATED / f'{name}.csv')
    if list(old.columns) != list(new.columns) or old.shape != new.shape:
        raise AssertionError(f'{name}: shape or columns differ')
    maximum = 0.0
    for column in old:
        if pd.api.types.is_numeric_dtype(old[column]):
            a, b = old[column].to_numpy(float), new[column].to_numpy(float)
            np.testing.assert_allclose(a, b, rtol=1e-7, atol=1e-7, equal_nan=True,
                                       err_msg=f'{name}.{column}')
            valid = np.isfinite(a) & np.isfinite(b)
            if valid.any():
                maximum = max(maximum, float(np.max(abs(a[valid] - b[valid]))))
        elif not old[column].equals(new[column]):
            raise AssertionError(f'{name}.{column}: labels differ')
    checks[name] = {'rows': len(new), 'columns': len(new.columns),
                    'max_absolute_error': maximum}
report = {'status': 'passed', 'rtol': 1e-7, 'atol': 1e-7, 'tables': checks}
(GENERATED / 'table_comparison.json').write_text(json.dumps(report, indent=2) + '\n')
print(f'Validated all {len(TABLES)} manuscript tables against archived-data reproduction.')
