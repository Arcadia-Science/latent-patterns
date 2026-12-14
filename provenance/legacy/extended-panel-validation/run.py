import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import sys,json,time,joblib
import numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
from sklearn.metrics import log_loss
from threadpoolctl import threadpool_limits
O=Path('outputs/extended-panel-validation');R=Path('outputs/measurement-panel-v1.0.0');sys.path.insert(0,str(R/'code'))
from panel import extended,panels,TIMES,BASE_NAMES,NEW_NAMES
from simulate_population import genome,parameters,geometry,build_solver
from measurement_benchmark import develop,observe
LOCI=['a','b','Du','Dv','k','mu'];MARKERS=[29,239,449,659,834,964]
def mapping(G,Y,rep,n):
 rng=np.random.default_rng(np.random.SeedSequence([2027100700,rep,81,n]));ix=np.arange(len(G)) if n==1000 else rng.choice(len(G),n,replace=False);G=G[ix];Y=Y[ix];keep=Y.std(0)>1e-10;Z=Y[:,keep];Z-=Z.mean(0);Z/=np.linalg.norm(Z,axis=0)
 x=G.astype(float)-1;d=(G==1).astype(float);x-=x.mean(0);d-=d.mean(0);x/=np.linalg.norm(x,axis=0);d-=x*np.sum(x*d,axis=0);d/=np.linalg.norm(d,axis=0);Q=np.ascontiguousarray(np.r_[x.T,d.T])
 def score(Z):
  q=Q@Z;s=q[:1000]**2+q[1000:]**2;return -.5*n*np.log10(np.maximum(1-s,1e-15))
 obs=score(Z);null=np.empty((999,sum(keep)))
 for b in range(999):null[b]=score(Z[rng.permutation(n)]).max(0)
 lod=np.full((1000,Y.shape[1]),np.nan);lod[:,keep]=obs
 cp=np.ones((6,Y.shape[1]));gp=cp.copy();cp[:,keep]=(1+np.sum(null[:,None,:]>=obs[MARKERS][None],axis=0))/1000;gp[:,keep]=(1+np.sum(null.max(1)[:,None,None]>=obs[MARKERS][None],axis=0))/1000
 # Direct least squares validates the implementation at all six causal markers.
 errs=[]
 for m in MARKERS:
  D=np.c_[np.ones(n),G[:,m]-1,G[:,m]==1];v=Y[:,2];fit=D@np.linalg.lstsq(D,v,rcond=None)[0];direct=.5*n*np.log10(np.sum((v-v.mean())**2)/np.sum((v-fit)**2));errs.append(abs(direct-lod[m,2]))
 assert max(errs)<1e-7
 np.savez_compressed(O/'populations'/f'mapping_{rep:02}_n{n}.npz',lod=lod,permutation_maxima=null,variable=keep,causal_joint_p=gp,causal_genome_p=cp,selected_indices=ix,threshold=np.quantile(null.max(1),.95),OLS_error=max(errs))
def one(rep):
 threadpool_limits(1);start=time.time();seed=2027100700+rep;dest=O/'populations'/f'population_{rep:02}.npz';mask,nbr=geometry(40)
 if not dest.exists():
  G=genome(1000,seed);P,E=parameters(G,seed);F,history=develop(P,mask,nbr,seed,workers=4)
  base,checks=observe(F,mask,E,history,seed,True);initial=np.ascontiguousarray(F[:,-1][:,:,mask],dtype=float);delta=.05*initial[:,1].mean(1);fn=build_solver()
  def branch(i):
   out=np.empty((2,len(TIMES),2,mask.sum()))
   for b in [0,1]:
    state=initial[i].copy();state[1]+=b*delta[i]
    assert fn(int(mask.sum()),nbr,np.ascontiguousarray(P[i]),state,len(TIMES),TIMES,.05,out[b])==0
   return i,out
  A=np.empty((1000,2,len(TIMES),2,mask.sum()))
  with ThreadPoolExecutor(max_workers=4) as ex:
   for i,v in ex.map(branch,range(1000)):A[i]=v
  ext=extended(A,P,mask,np.random.SeedSequence([seed,70]),np.random.SeedSequence([seed,71]))
  assert all(np.isfinite(v).all() for v in ext.values())
  np.savez_compressed(dest,genotypes=G,parameters=P,baseline=base,seed=seed,**ext)
  # Retain the state needed for retrospective joint chemical measurements.
  np.savez_compressed(O/'populations'/f'endpoint_fields_{rep:02}.npz',fields=initial.astype(np.float32),mask=mask,seed=seed,cv_history=history)
  (O/'populations'/f'checks_{rep:02}.json').write_text(json.dumps(dict(seed=seed,baseline=checks,positive_states=bool(A.min()>0),pulse_error=float(np.max(abs((A[:,1,0,1]-A[:,0,0,1])-delta[:,None])))),indent=2))
  del A,F,initial,ext
 print('Population',rep,'measurements ready',round(time.time()-start),flush=True)
 z=np.load(dest);G=z['genotypes'];Y=np.c_[z['baseline'],z['ideal'],z['limited']]
 for n in [1000,250]:
  if not (O/'populations'/f'mapping_{rep:02}_n{n}.npz').exists():mapping(G,Y,rep,n)
  print('Population',rep,'mapped',n,round(time.time()-start),flush=True)
 locked=joblib.load(O/'locked_pilot_models.joblib');Xs=panels(z);rows=[]
 for (l,kind,p),model in locked['models'].items():
  y=G[:,MARKERS[LOCI.index(l)]];prob=model.predict_proba(Xs[p]);assert np.isfinite(prob).all() and np.allclose(prob.sum(1),1)
  prior=locked['priors'][l];gain=(log_loss(y,np.tile(prior,(len(y),1)),labels=[0,1,2])-log_loss(y,prob,labels=[0,1,2]))/np.log(2)
  rows.append(dict(population=rep,locus=l,model=kind,panel=p,bits=gain,accuracy=np.mean(prob.argmax(1)==y)))
 pd.DataFrame(rows).to_csv(O/'populations'/f'prediction_{rep:02}.csv',index=False)
 print('Population',rep,'COMPLETE',round(time.time()-start),flush=True);return rep
if __name__=='__main__':
 import multiprocessing as mp
 with mp.get_context('spawn').Pool(2,maxtasksperchild=1) as pool:print(pool.map(one,range(1,21),chunksize=1))
