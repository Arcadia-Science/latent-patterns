from pathlib import Path
import numpy as np,csv,json,subprocess
O=Path('outputs/panel-size-development-50');S=[100,250,500,1000];ages=np.arange(0,121,5);L=['a','b','Du','Dv','k','mu']
D=np.zeros((4,20,25,50,6),bool);P=np.zeros_like(D,dtype=float);checks=[]
for si,n in enumerate(S):
 for r in range(20):
  z=np.load(O/'populations'/f'mapping_{r+1:02}_n{n}.npz');P[si,r]=z['causal_adjusted_p'];D[si,r]=P[si,r]<=.05
  checks.append(dict(population=r+1,n=n,OLS_error=float(z['OLS_error']),threshold=float(np.sort(z['permutation_maxima'])[-50]),elapsed=float(z['elapsed'])))
endpoint=[]
for n in [250,1000]:
 si=S.index(n)
 for rep in range(1,21):
  old=np.load(f'outputs/extended-panel-validation/populations/mapping_{rep:02}_n{n}.npz')
  new=np.load(O/'populations'/f'mapping_{rep:02}_n{n}.npz')
  oldL=old['lod'][[29,239,449,659,834,964],:50].T
  err=float(np.nanmax(abs(new['causal_lod'][-1]-oldL)))
  assert np.allclose(new['causal_lod'][-1],oldL,rtol=2e-6,atol=1e-5,equal_nan=False) or np.allclose(np.nan_to_num(new['causal_lod'][-1]),np.nan_to_num(oldL),rtol=2e-6,atol=1e-5)
  endpoint.append(dict(n=n,population=rep,endpoint_lod_max_error_float32=err,historical_full50_success=bool((old['causal_joint_p'][:,:50]<=.05).any(axis=1).all()),new_time_family_full50_success=bool(D[si,rep-1,-1].any(axis=0).all())))
(O/'matched_endpoint_comparison.json').write_text(json.dumps(endpoint,indent=2))
np.savez_compressed(O/'recovery_arrays.npz',detected=D,adjusted_p=P,sizes=S,times=ages,loci=L)
with (O/'detection_long.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['n','population','time','measurement_id','locus','detected'])
 for si,n in enumerate(S):
  for r in range(20):
   for j,t in enumerate(ages):
    for m in range(50):
     for l in range(6):w.writerow([n,r+1,t,m+1,L[l],int(D[si,r,j,m,l])])
(O/'mapping_checks.json').write_text(json.dumps(checks,indent=2))
subprocess.run(['/usr/local/bin/Rscript',str(O/'code/optimize.R'),str(O)],check=True)
