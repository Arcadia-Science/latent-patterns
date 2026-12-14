"""One command for the paper's supported from-seed scientific results.

The archived quick reproduction remains scripts/reproduce.py. This command
regenerates scientific inputs and checks them against the frozen evidence.
"""
from pathlib import Path
import argparse,json,subprocess,sys,time
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--workers',type=int,default=6);p.add_argument('--stage',choices=['all','benchmark','development','panels','dv','coarse','validation','reference-summaries','summaries','compare','figures'],default='all');a=p.parse_args()
if a.workers<1:p.error('workers must be positive')
commands={
 'benchmark':['study_from_seed.py','benchmark','--workers',str(a.workers)],
 'development':['development_cohort.py','--workers',str(a.workers)],
 'panels':['study_from_seed.py','panels','--workers',str(a.workers)],
 'dv':['study_from_seed.py','dv','--workers',str(a.workers)],
 'coarse':['study_from_seed.py','coarse'],
 'validation':['validation_status.py','--require-complete'],
 'reference-summaries':['reproduce.py'],
 'summaries':['reproduce.py','--from-seed'],
 'compare':['compare_reproductions.py'],
 'figures':['figures.py','--from-seed']}
for stage in (commands if a.stage=='all' else [a.stage]):
 print('PAPER STAGE:',stage,flush=True);command=commands[stage];subprocess.run([sys.executable,str(R/'scripts'/command[0]),*command[1:]],check=True)
print('Requested paper stages complete.',flush=True)
