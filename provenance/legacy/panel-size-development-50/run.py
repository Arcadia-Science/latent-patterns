import os
for k in ['VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import sys,time,json,hashlib,argparse
import numpy as np
from concurrent.futures import ThreadPoolExecutor,as_completed
ROOT=Path.cwd();O=ROOT/'outputs/panel-size-development-50';sys.path.insert(0,str(ROOT/'outputs/turing-qtl'));sys.path.insert(0,str(ROOT/'outputs/measurement-panel-v1.0.0/code'))
from simulate_population import genome,parameters,geometry,build_solver,run_one
from measurement_benchmark import observe,NAMES,DENSE_TIMES
from panel import NEW_NAMES,TIMES,extended
mask,nbr=geometry(40);fn=build_solver();N=int(mask.sum());markers=[29,239,449,659,834,964];ages=DENSE_TIMES

def extensions(initial,p,step=.05,return_raw=False):
 A=np.empty((2,7,2,N));delta=.05*initial[1].mean()
 for branch in range(2):
  s=initial.copy();s[1]+=branch*delta
  assert fn(N,nbr,p,s,7,TIMES,step,A[branch])==0
 u,v=initial;mu=u.mean();mv=v.mean();moment=(u*u*v).mean();means=A.mean(-1);act=p[2]*A[0,:,0]**2*A[0,:,1];am=act.mean(-1);lag=am[0]
 for j in range(1,6):
  decay=np.exp(-(TIMES[j]-TIMES[j-1])/.5);lag=decay*lag+(1-decay)*.5*(am[j]+am[j-1])
 rms=lambda x:np.sqrt(np.mean(x*x))
 z=np.array([moment,(u*v).mean()-mu*mv,moment-(u*u).mean()*mv,(means[0,2,0]-mu)/.05,(means[0,2,1]-mv)/.05,rms(A[0,5]-A[0,0]),am[0],act[0].std()/am[0],lag-am[0],(delta-(means[1,2,1]-means[0,2,1]))/.05,means[1,5,0]-means[0,5,0],rms(A[1,5]-A[0,5]),rms(A[1,6]-A[0,6])])
 return (z,A) if return_raw else z

def measure(rep):
 dest=O/'populations'/f'measurements_{rep:02}.npz'
 if dest.exists():return
 start=time.time();seed=2027100700+rep;ref=np.load(ROOT/f'outputs/extended-panel-validation/populations/population_{rep:02}.npz');g=genome(1000,seed);p,e=parameters(g,seed)
 assert np.array_equal(g,ref['genotypes']) and np.array_equal(p,ref['parameters'])
 def one(i):
  F=run_one(fn,p[i],mask,nbr,ages,seed,i);small=np.ascontiguousarray(F[:,:,mask],dtype=float)
  ex=np.stack([extensions(s,p[i]) for s in small]);return i,F,ex
 F=np.empty((1000,25,2,40,40),np.float32);extra=np.empty((1000,25,13))
 with ThreadPoolExecutor(max_workers=8) as pool:
  for ii,f,x in pool.map(one,range(1000)):
   F[ii]=f;extra[ii]=x
   if (ii+1)%100==0:print(f'Population {rep}: measured {ii+1}/1000; {time.time()-start:.0f}s',flush=True)
 U=F[:,:,0][:,:,mask].astype(float);history=U.std(2)/U.mean(2);del U
 ys=[]
 for j,t in enumerate(ages):
  y,_=observe(F[:,[0,min(j,4),max(j-1,0),j]],mask,e,history,seed)
  if t<20:y[:,NAMES.index('early_u_cv')]=np.nan
  if t<40:y[:,NAMES.index('pattern_by40')]=np.nan
  if t==0:y[:,NAMES.index('late_change_rms')]=np.nan;y[:,NAMES.index('contrast_time_average')]=np.nan
  else:y[:,NAMES.index('contrast_time_average')]=np.sum((history[:,1:j+1]+history[:,:j])*.5*np.diff(ages[:j+1]),axis=1)/t
  cross=history[:,:j+1]>=.1;y[:,NAMES.index('restricted_onset_delay')]=np.where(cross.any(1),ages[cross.argmax(1)],t);ys.append(y)
 base=np.stack(ys,axis=1);err0=float(abs(base[:,-1]-ref['baseline']).max());err1=float(abs(extra[:,-1]-ref['ideal']).max());assert err0<1e-7 and err1<1e-7,(err0,err1)
 checks=dict(rep=rep,seed=seed,baseline_endpoint_error=err0,ideal_endpoint_error=err1)
 if rep==1:
  validation=[];half=[]
  for i,j in [(0,0),(40,4),(200,8),(500,12),(700,20),(999,24)]:
   ini=np.ascontiguousarray(F[i,j][:,mask],dtype=float);ex,A=extensions(ini,p[i],return_raw=True)
   frozen=extended(A[None],p[i:i+1],mask,123,124)['ideal'][0];validation.append(abs(frozen-ex));half.append(abs(extensions(ini,p[i],.025)-ex))
  checks['frozen_function_max_error']=np.max(validation,axis=0).tolist();checks['half_step_max_error']=np.max(half,axis=0).tolist();assert np.max(validation)<1e-7
 oldix=np.load(ROOT/f'outputs/extended-panel-validation/populations/mapping_{rep:02}_n250.npz')['selected_indices'];rng=np.random.default_rng(np.random.SeedSequence([seed,5050]));rest=np.setdiff1d(np.arange(1000),oldix);order=np.r_[oldix,rng.permutation(rest)]
 np.savez_compressed(dest,genotypes=g,parameters=p,measurements=np.concatenate([base,extra],axis=2),names=np.array(NAMES+NEW_NAMES),times=ages,seed=seed,subsample_order=order)
 (O/'populations'/f'checks_{rep:02}.json').write_text(json.dumps(checks,indent=2));print('MEASURED',rep,round(time.time()-start),checks,flush=True)

def mapping(rep,n):
 dest=O/'populations'/f'mapping_{rep:02}_n{n}.npz'
 if dest.exists():return
 start=time.time();z=np.load(O/'populations'/f'measurements_{rep:02}.npz');ix=z['subsample_order'][:n];G=z['genotypes'][ix];flat=z['measurements'][ix].reshape(n,-1);available=np.isfinite(flat).all(0);variable=np.zeros(1250,bool);variable[available]=flat[:,available].std(0)>1e-10;cols=np.flatnonzero(variable)
 C=flat[:,cols]-flat[:,cols].mean(0);C/=np.linalg.norm(C,axis=0)
 x=G.astype(float)-1;d=(G==1).astype(float);x-=x.mean(0);d-=d.mean(0);x/=np.linalg.norm(x,axis=0);d-=x*np.sum(x*d,axis=0);d/=np.linalg.norm(d,axis=0);Q=np.ascontiguousarray(np.r_[x.T,d.T]);assert np.isfinite(Q).all()
 def score(C):
  dot=Q@C;r2=dot[:1000]**2+dot[1000:]**2;return -.5*n*np.log10(np.maximum(1-r2,1e-15))
 L=score(C);null=np.empty(999);rng=np.random.default_rng(np.random.SeedSequence([int(z['seed']),50100,n]))
 for b in range(999):
  null[b]=score(C[rng.permutation(n)]).max()
  if (b+1)%250==0:print('PERM',rep,n,b+1,round(time.time()-start),flush=True)
 adj=np.full((6,1250),np.nan);adj[:,cols]=(1+(null[:,None,None]>=L[markers][None]).sum(0))/1000;adj[:,available&~variable]=1
 allL=np.full((1000,1250),np.nan,dtype=np.float32);allL[:,cols]=L;allL[:,available&~variable]=0
 errs=[]
 for q,m in enumerate(markers):
  col=cols[np.linspace(0,len(cols)-1,6,dtype=int)[q]];y=flat[:,col];D=np.c_[np.ones(n),G[:,m]-1,G[:,m]==1];fit=D@np.linalg.lstsq(D,y,rcond=None)[0];lod=.5*n*np.log10(np.sum((y-y.mean())**2)/np.sum((y-fit)**2));errs.append(abs(lod-L[m,np.where(cols==col)[0][0]]))
 assert max(errs)<1e-6,errs
 np.savez_compressed(dest,genome_lod=allL.reshape(1000,25,50),causal_adjusted_p=adj.T.reshape(25,50,6),causal_lod=allL[markers].T.reshape(25,50,6),permutation_maxima=null,available=available.reshape(25,50),selected_indices=ix,n=n,seed=z['seed'],OLS_error=max(errs),elapsed=time.time()-start)
 print('MAPPED',rep,n,round(time.time()-start),flush=True)
if __name__=='__main__':
 pa=argparse.ArgumentParser();pa.add_argument('mode',choices=['measure','map']);pa.add_argument('--rep',type=int,default=0);args=pa.parse_args()
 for rep in ([args.rep] if args.rep else range(1,21)):
  if args.mode=='measure':measure(rep)
  else:
   while not (O/'populations'/f'checks_{rep:02}.json').exists():time.sleep(10)
   for n in [100,250,500,1000]:mapping(rep,n)
