import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
import sys,json,time
from pathlib import Path
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,'outputs/turing-qtl')
from simulate_population import build_solver,geometry
O=Path('outputs/extended-measurement-pilot');W=Path('work/extended-measurement-pilot')
z=np.load('outputs/phenotype-atlas/data/population_three_times.npz');B=np.load('outputs/turing-qtl/measurement-study/baseline/analysis.npz')
F=z['fields'][:,0].copy();P=z['parameters'];G=z['genotypes'];mask,nbr=geometry(40);assert np.array_equal(G,B['genotypes'])
assert np.max(abs(F[:,0].mean(1)-B['measurements'][:,2]))<1e-6
T=np.array([0.,.01,.05,.1,.5,1.,5.]);delta=.05*F[:,1].mean(1);fn=build_solver();t0=time.time()
def one(i,scale=.05):
 out=[]
 for branch in [0,1]:
  initial=F[i].copy();initial[1]+=branch*delta[i];a=np.empty((len(T),2,mask.sum()))
  status=fn(int(mask.sum()),nbr,np.ascontiguousarray(P[i]),np.ascontiguousarray(initial),len(T),T,scale,a)
  assert status==0;out.append(a)
 return i,np.array(out)
A=np.empty((len(F),2,len(T),2,mask.sum()))
with ThreadPoolExecutor(max_workers=4) as ex:
 for i,a in ex.map(one,range(len(F))):A[i]=a
print('Continuations complete',time.time()-t0,flush=True)
checks=[]
for i in np.linspace(0,999,40,dtype=int):
 _,fine=one(i,.025);checks.append(np.max(abs(fine-A[i])))
np.savez_compressed(W/'continuations.npz',fields=A,times=T,parameters=P,genotypes=G,delta=delta,mask=mask)
(O/'solver_validation.json').write_text(json.dumps(dict(initial_mean_U_difference=float(np.max(abs(F[:,0].mean(1)-B['measurements'][:,2]))),halved_step_max_field_absolute_difference=float(max(checks)),halved_step_median_max_field_absolute_difference=float(np.median(checks)),individuals=1000,branches=2,seconds=time.time()-t0),indent=2))
