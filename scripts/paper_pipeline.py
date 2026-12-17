"""Regenerate the manuscript from the frozen study designs."""
import argparse
from pathlib import Path
import subprocess
import sys

SCRIPTS = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--workers', type=int, default=6)
parser.add_argument('--validate-archive', action='store_true',
                    help='Also check historical inputs and compare the simulated arrays')
studies = ('benchmark', 'development', 'panels', 'dv', 'coarse')
stages = (*studies, 'summaries', 'validation', 'figures')
parser.add_argument('--stage', choices=('all', *stages, 'compare', 'reference-summaries'), default='all')
args = parser.parse_args()
if args.workers < 1:
    parser.error('workers must be positive')

def run(script, *options):
    subprocess.run([sys.executable, str(SCRIPTS / script), *options], check=True)

if args.validate_archive:
    run('verify.py', '--archive')
for stage in stages if args.stage == 'all' else [args.stage]:
    print(f'Running {stage}', flush=True)
    if stage in studies:
        options = ['--workers', str(args.workers)]
        if args.validate_archive:
            options.append('--validate-archive')
        if stage == 'development':
            run('development_cohort.py', *options)
        else:
            run('study_from_seed.py', stage, *options)
    elif stage in ('compare', 'validation'):
        run('validate.py')
    elif stage == 'reference-summaries':
        run('reproduce.py', '--archive')
    else:
        run('reproduce.py' if stage == 'summaries' else 'figures.py')
