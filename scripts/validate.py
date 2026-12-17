"""Independently compare generated manuscript outputs with the frozen publication baseline."""
import json
import numpy as np
import pandas as pd
if __package__:
    from .verify import verify, ROOT
else:
    from verify import verify, ROOT

TABLES = ('benchmark_mapping', 'coarse_coefficients', 'coarse_recovery', 'developmental_recovery',
          'dv_background', 'dv_background_summary', 'dv_fresh', 'measurement_recovery', 'panel_curves',
          'panel_population_curves', 'parameter_prediction', 'replicate_endpoint_counts', 'replicate_endpoint_lod')
TOL = 1e-7

def compare_numbers(expected, actual, key=''):
    if isinstance(expected, dict):
        if expected.keys() != actual.keys():
            raise ValueError(f"Summary keys differ at {key}")
        for name, value in expected.items():
            if name not in ('parameter_prediction_source', 'checks'):  # prose describing input provenance
                compare_numbers(value, actual[name], f'{key}.{name}')
    elif isinstance(expected, list):
        if len(expected) != len(actual):
            raise ValueError(f"Summary length differs at {key}")
        for i, value in enumerate(expected):
            compare_numbers(value, actual[i], f'{key}[{i}]')
    elif isinstance(expected, float):
        np.testing.assert_allclose(actual, expected, rtol=TOL, atol=TOL, err_msg=key)
    else:
        np.testing.assert_equal(actual, expected, err_msg=key)

def compare_results(root):
    verify(root)
    reference = root / 'reference'
    paper = root / 'build/from_seed/paper'
    compare_numbers(json.loads((reference/'paper_numbers.json').read_text()),
                    json.loads((paper/'paper_numbers.json').read_text()))
    results = {}
    for name in TABLES:
        expected = pd.read_csv(reference/'tables'/f'{name}.csv.gz')
        actual = pd.read_csv(paper/f'{name}.csv')
        if not expected.columns.equals(actual.columns) or expected.shape != actual.shape:
            raise ValueError(f"{name}: columns or dimensions differ")
        maximum = 0.
        for col in expected:
            a, b = expected[col], actual[col]
            if not a.isna().equals(b.isna()):
                raise ValueError(f'{name}.{col}: missingness differs')
            if pd.api.types.is_float_dtype(a) and col not in ('detected_populations', 'scale', 'adjusted_p', 'p'):
                np.testing.assert_allclose(b, a, rtol=TOL, atol=TOL, equal_nan=True, err_msg=f'{name}.{col}')
                maximum = max(maximum, (a-b).abs().max())
            else:
                np.testing.assert_array_equal(b.to_numpy(), a.to_numpy(), err_msg=f'{name}.{col}')
        results[name] = dict(rows=len(actual), max_absolute_error=maximum)
    return dict(status='passed', tables=results, rtol=TOL, atol=TOL)


def validate(root=ROOT):
    paper = root/'build/from_seed/paper'
    path = paper/'table_comparison.json'
    try:
        report = compare_results(root)
    except (AssertionError, OSError, KeyError, ValueError, TypeError) as error:
        if paper.is_dir():
            write_report(path, dict(status='failed', error=str(error)))
        raise
    write_report(path, report)
    return report


def write_report(path, report):
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(report, indent=2)+'\n')
    temp.replace(path)


if __name__ == '__main__':
    print(json.dumps(validate(), indent=2))
