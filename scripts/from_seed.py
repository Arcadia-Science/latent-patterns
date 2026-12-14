"""Run the Python-only paper pipeline from any working directory."""
import os,sys
from pathlib import Path
# One BLAS thread gives predictable permutation arithmetic and avoids oversubscription.
for name in ['VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
 os.environ[name]='1'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pipeline.run import main
if __name__=='__main__':main()
