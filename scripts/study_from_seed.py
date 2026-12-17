"""Run one manuscript-scoped study without the historical import chain."""
import os,sys,argparse
from pathlib import Path
for k in ['VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R))
os.environ.setdefault('MPLCONFIGDIR',str(R/'build/mpl'))
os.environ.setdefault('XDG_CACHE_HOME',str(R/'build/cache'))
p=argparse.ArgumentParser();p.add_argument('study',choices=['benchmark','panels','dv','coarse']);p.add_argument('--workers',type=int,default=3);p.add_argument('--population-only',action='store_true');p.add_argument('--validate-archive',action='store_true');a=p.parse_args()
if a.study=='benchmark':
 from workflows.benchmark import run
 run(a.workers,validate_archive=a.validate_archive)
elif a.study=='panels':
 from workflows.panels import run
 run(a.workers,a.population_only,validate_archive=a.validate_archive)
elif a.study=='dv':
 from workflows.dv import run
 run(a.workers,validate_archive=a.validate_archive)
else:
 from workflows.coarse import run
 run(validate_archive=a.validate_archive)
