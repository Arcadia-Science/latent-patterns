import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='4'
from pathlib import Path
import numpy as np,pandas as pd,json,time
from threadpoolctl import threadpool_limits
threadpool_limits(4)
O=Path('outputs/extended-measurement-pilot');z=np.load(O/'measurements.npz');Y=z['measurements'];G=z['genotypes'];names=z['names'];n=len(Y);keep=Y.std(0)>1e-10;Z=Y[:,keep];Z=(Z-Z.mean(0))/np.sqrt(np.sum((Z-Z.mean(0))**2,axis=0))
x=G.astype(float)-1;d=(G==1).astype(float);x-=x.mean(0);d-=d.mean(0);x/=np.linalg.norm(x,axis=0);d-=x*np.sum(x*d,axis=0);d/=np.linalg.norm(d,axis=0);Q=np.ascontiguousarray(np.r_[x.T,d.T])
def score(Z):
 D=Q@Z;ss=D[:1000]**2+D[1000:]**2
 return -.5*n*np.log10(np.maximum(1-ss,1e-15))
obs=score(Z);rng=np.random.default_rng(773819);null=np.empty((999,sum(keep)));start=time.time()
for i in range(999):
 null[i]=score(Z[rng.permutation(n)]).max(0)
 if (i+1)%250==0:print('Mapping permutations',i+1,time.time()-start,flush=True)
thr=np.quantile(null.max(1),.95);specific=np.quantile(null,.95,axis=0);lod=np.full((1000,Y.shape[1]),np.nan);lod[:,keep]=obs
np.savez_compressed(O/'mapping.npz',lod=lod,names=names,permutation_maxima=null,variable=keep,joint_threshold=thr,per_trait_threshold=specific)
rows=[];markers=[29,239,449,659,834,964];loci=['a','b','Du','Dv','k','mu']
for j,name in enumerate(names):
 for l,m in zip(loci,markers):
  val=lod[m,j];p=(1+np.sum(null.max(1)>=val))/1000 if np.isfinite(val) else 1
  rows.append(dict(measurement=name,locus=l,lod=val,joint_p=p,joint_significant=bool(p<=.05),joint_threshold=thr))
pd.DataFrame(rows).to_csv(O/'causal_mapping.csv',index=False)
# Direct OLS validation at causal marker and multiple kinds of measurement.
errors=[]
for m in markers:
 for j in [2,37,46,57]:
  D=np.c_[np.ones(n),G[:,m]-1,G[:,m]==1];v=Y[:,j];fit=D@np.linalg.lstsq(D,v,rcond=None)[0];direct=.5*n*np.log10(np.sum((v-v.mean())**2)/np.sum((v-fit)**2));errors.append(abs(direct-lod[m,j]))
assert max(errors)<1e-7
(O/'mapping_validation.json').write_text(json.dumps(dict(direct_OLS_max_error=max(errors),permutations=999,threshold=float(thr),observers=int(sum(keep)),total_columns=Y.shape[1]),indent=2));print('Mapping complete',thr,flush=True)
