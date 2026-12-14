"""Summarize the complete from-seed validation without claiming unfinished studies."""
from pathlib import Path
import argparse
import json

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--require-complete', action='store_true')
args = parser.parse_args()
base = ROOT / 'build/from_seed'
names = ['benchmark', *[f'development_{i:02}' for i in range(1, 21)], 'panels', 'dv', 'coarse']
reports = {}
for name in names:
    path = base / name / 'validation.json'
    if not path.exists():
        reports[name] = {'status': 'pending'}
        continue
    report = json.loads(path.read_text())
    checks = report.get('checks', {})
    reports[name] = {
        'status': report['status'],
        'comparisons': len(checks),
        'max_absolute_error': max((v.get('max_absolute_error', v.get('max_absolute_difference', 0)) for v in checks.values()), default=0),
        'report': str(path.relative_to(ROOT)),
    }
complete = all(r['status'] == 'passed' for r in reports.values())
result = {'complete': complete, 'studies': reports}
base.mkdir(parents=True, exist_ok=True)
(base / 'validation_status.json').write_text(json.dumps(result, indent=2) + '\n')
passed = sum(r['status'] == 'passed' for r in reports.values())
print(f'{passed}/{len(names)} study units validated. Complete: {complete}')
for name, r in reports.items():
    if r['status'] != 'passed':
        print(f"  {name}: {r['status']}")
if args.require_complete and not complete:
    raise SystemExit(1)
