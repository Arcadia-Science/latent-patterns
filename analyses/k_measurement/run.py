"""Remeasure existing E1 endpoints; no developmental simulations. See README.md."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']: os.environ[key]='1'
from pathlib import Path
import numpy as np, pandas as pd, json, hashlib
from concurrent.futures import ThreadPoolExecutor
import argparse
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--out",type=Path,default=Path("build/k-measurement-mechanism"))
parser.add_argument("--workers",type=int,default=2)
args=parser.parse_args()
ROOT=Path(__file__).resolve().parents[2]; O=args.out; S=ROOT/'data/raw/extended-panel-validation'; (O/'populations').mkdir(parents=True,exist_ok=True)
WIDTHS=[1,2,4,5,8,10,20,40]; LOCI=['a','b','Du','Dv','k','mu']; MARKERS=[29,239,449,659,834,964]
def one(rep):
 z=np.load(S/'populations'/f'population_{rep:02}.npz'); f=np.load(S/'populations'/f'endpoint_fields_{rep:02}.npz'); old=np.load(S/'populations'/f'mapping_{rep:02}_n250.npz'); ix=old['selected_indices']; G=z['genotypes'][ix]; P=z['parameters'][ix]; u,v=f['fields'][ix].astype(float).transpose(1,0,2); mask=f['mask']; n=len(ix); moment=(u*u*v).mean(1); rate=P[:,2]*moment; mu=u.mean(1); target=(P[:,0]+P[:,1])/P[:,3]
 balance=pd.DataFrame(dict(population=rep,individual_index=ix,relative_V_balance=(rate-P[:,1])/P[:,1],relative_U_balance=(mu-target)/target,moment=moment,rate=rate,b=P[:,1],k=P[:,2]))
 Y=[]; dec=[]; maxerr=0.
 for w in WIDTHS:
  counts=mask.reshape(40//w,w,40//w,w).sum((1,3)); good=counts>0; weights=counts[good]/counts.sum()
  def block(x):
   a=np.zeros((n,40,40)); a[:,mask]=x
   return a.reshape(n,40//w,w,40//w,w).sum((2,4))[:,good]/counts[good]
  bu,bv,bu2,bm=map(block,[u,v,u*u,u*u*v]); coarse=np.sum(bu**2*bv*weights,1); varterm=np.sum(bv*(bu2-bu**2)*weights,1); covterm=np.sum((bm-bu2*bv)*weights,1)
  err=max(np.max(abs(moment-coarse-varterm-covterm)),np.max(abs((bm*weights).sum(1)-moment))); maxerr=max(maxerr,err)
  assert err<1e-10
  Y.append(coarse);dec.append(pd.DataFrame(dict(population=rep,individual_index=ix,block_width=w,moment=moment,coarse=coarse,variance_term=varterm,covariance_term=covterm,relative_error=(coarse-moment)/moment)))
 Y.extend([rate,(P[:,2,None]*u*u*v/(1+P[:,2,None]*u*u*v)).mean(1)]);Y=np.array(Y).T;names=[f'block_{w}' for w in WIDTHS]+['native_rate','saturated_rate']
 x=G.astype(float)-1;d=(G==1).astype(float);x-=x.mean(0);d-=d.mean(0);x/=np.linalg.norm(x,axis=0);d-=x*np.sum(x*d,axis=0);d/=np.linalg.norm(d,axis=0);Q=np.ascontiguousarray(np.r_[x.T,d.T]); Z=Y-Y.mean(0);Z/=np.linalg.norm(Z,axis=0)
 def score(a):
  q=Q@a;r=q[:G.shape[1]]**2+q[G.shape[1]:]**2;return -.5*n*np.log10(np.maximum(1-r,1e-15))
 lod=score(Z); rng=np.random.default_rng(2026101400+rep); null=np.array([score(Z[rng.permutation(n)]).max(0) for _ in range(999)]); p=(1+(null.max(1)[:,None,None]>=lod[MARKERS][None]).sum(0))/1000;pg=(1+(null[:,None,:]>=lod[MARKERS][None]).sum(0))/1000
 errors=[]
 for m in MARKERS:
  D=np.c_[np.ones(n),G[:,m].astype(float)-1,G[:,m]==1];fit=D@np.linalg.lstsq(D,Y,rcond=None)[0];direct=.5*n*np.log10(((Y-Y.mean(0))**2).sum(0)/((Y-fit)**2).sum(0));errors.append(np.max(abs(direct-lod[m])))
 assert max(errors)<1e-7
 rows=[dict(population=rep,measurement=name,locus=l,lod=lod[m,j],p=p[i,j],genome_only_p=pg[i,j],detected=p[i,j]<=.05) for i,(l,m) in enumerate(zip(LOCI,MARKERS)) for j,name in enumerate(names)]
 np.savez_compressed(O/'populations'/f'{rep:02}.npz',measurements=Y,selected_indices=ix,lod=lod,permutation_maxima=null,p=p)
 print('Completed',rep,'max algebra error',maxerr,flush=True)
 return balance,pd.concat(dec),pd.DataFrame(rows),dict(population=rep,decomposition_error=maxerr,OLS_error=max(errors),original_moment_error=float(np.max(abs(moment-z['ideal'][ix,0]))))
if __name__=='__main__':
 with ThreadPoolExecutor(max_workers=args.workers) as ex: results=list(ex.map(one,range(1,21)))
 for i,name in enumerate(['balance','decomposition','mapping']): pd.concat([r[i] for r in results]).to_csv(O/f'{name}.csv.gz',index=False)
 (O/'validation.json').write_text(json.dumps([r[3] for r in results],indent=2))
