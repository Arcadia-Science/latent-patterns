"""Paper-only acquisition decomposition, calibrated mapping and parameter prediction.

Consumes regenerated developmental endpoints, never archived fields or indices.
"""
from pathlib import Path
import json,time
from . import parameter_prediction
import numpy as np
import pandas as pd
from .common import ROOT,MASK,Store,save_npz,write_json,check_array,marker_basis
LOCI=['a','b','Du','Dv','k','mu'];MARKERS=[29,239,449,659,834,964]

def endpoint_population(rep):
 out=ROOT/f'build/from_seed/development_{rep:02}'
 from pipeline.run import digest
 completion=json.loads((out/'completion.json').read_text())
 if completion['population']!=rep or not completion['checks']['extension_port_vs_frozen_observer']['passed']:
  raise RuntimeError(f'Incomplete developmental population {rep}')
 stages=json.loads((out/'stages.json').read_text())
 def verify(key,path):
  expected=stages.get(key,{}).get('files',{}).get(str(path.relative_to(out)))
  if not path.is_file() or expected != digest(path):
   raise RuntimeError(f'Invalid developmental checkpoint: {path}')
 verify('genetics',out/'genetics.npz')
 z=np.load(out/'genetics.npz');ix=z['subsample_order'][:250]
 if len(np.unique(ix))!=250 or ix.min()<0 or ix.max()>=len(z['genotypes']):
  raise ValueError(f'Invalid developmental subset for population {rep}')
 F=np.empty((250,2,int(MASK.sum())),dtype=np.float32)
 covered=np.zeros(len(ix),int)
 for path in sorted((out/'fields').glob('*.npy')):
  lo,hi=map(int,path.stem.split('_'));use=np.flatnonzero((ix>=lo)&(ix<hi))
  verify(f'fields_{path.stem}',path)
  chunk=np.load(path,mmap_mode='r')
  if chunk.shape!=(hi-lo,25,2,40,40):raise ValueError(f'Invalid field dimensions: {path}')
  covered[use]+=1
  if len(use):F[use]=chunk[ix[use]-lo,-1][:,:,MASK]
 if not np.all(covered==1):raise RuntimeError(f'Incomplete or overlapping endpoint fields for population {rep}')
 return ix,z['genotypes'][ix],z['parameters'][ix],F.astype(float)

def acquire(rep,ix,P,F,widths):
 u,v=F.transpose(1,0,2);n=len(u);moment=(u*u*v).mean(1);rate=P[:,2]*moment;target=(P[:,0]+P[:,1])/P[:,3]
 balance=pd.DataFrame(dict(population=rep,individual_index=ix,relative_V_balance=(rate-P[:,1])/P[:,1],relative_U_balance=(u.mean(1)-target)/target,moment=moment,rate=rate,b=P[:,1],k=P[:,2]))
 ys=[];rows=[]
 for w in widths:
  counts=MASK.reshape(40//w,w,40//w,w).sum((1,3));good=counts>0;weights=counts[good]/counts.sum()
  def block(x):
   a=np.zeros((n,40,40));a[:,MASK]=x
   return a.reshape(n,40//w,w,40//w,w).sum((2,4))[:,good]/counts[good]
  bu,bv,bu2,bm=map(block,[u,v,u*u,u*u*v]);coarse=np.sum(bu**2*bv*weights,1);var=np.sum(bv*(bu2-bu**2)*weights,1);cov=np.sum((bm-bu2*bv)*weights,1)
  np.testing.assert_allclose(moment,coarse+var+cov,rtol=0,atol=1e-10)
  ys.append(coarse);rows.append(pd.DataFrame(dict(population=rep,individual_index=ix,block_width=w,moment=moment,coarse=coarse,variance_term=var,covariance_term=cov,relative_error=(coarse-moment)/moment)))
 ys.extend([rate,(P[:,2,None]*u*u*v/(1+P[:,2,None]*u*u*v)).mean(1)])
 return np.array(ys).T,balance,pd.concat(rows,ignore_index=True)

def map_acquisitions(G,Y,rep,cfg):
 n=len(G);Q=marker_basis(G);Z=Y-Y.mean(0);Z/=np.linalg.norm(Z,axis=0)
 def score(a):
  v=Q@a;r2=v[:1000]**2+v[1000:]**2;return -.5*n*np.log10(np.maximum(1-r2,1e-15))
 lod=score(Z);rng=np.random.default_rng(cfg['permutation_seed_base']+rep)
 null=np.array([score(Z[rng.permutation(n)]).max(0) for _ in range(cfg['permutations'])])
 p=(1+(null.max(1)[:,None,None]>=lod[MARKERS][None]).sum(0))/(len(null)+1)
 pg=(1+(null[:,None,:]>=lod[MARKERS][None]).sum(0))/(len(null)+1)
 for m in MARKERS:
  X=np.c_[np.ones(n),G[:,m].astype(float)-1,G[:,m]==1];fit=X@np.linalg.lstsq(X,Y,rcond=None)[0]
  direct=.5*n*np.log10(((Y-Y.mean(0))**2).sum(0)/((Y-fit)**2).sum(0));np.testing.assert_allclose(direct,lod[m],rtol=0,atol=1e-7)
 return lod,null,p,pg

def coefficients(G,dec,rep,cfg):
 rows=[]
 for width,block in dec.groupby('block_width'):
  y=block[['moment','variance_term','covariance_term','coarse']].to_numpy()
  for locus in cfg['coefficient_loci']:
   marker=MARKERS[LOCI.index(locus)];g=G[:,marker].astype(float);X=np.c_[np.ones(len(g)),g-1,g==1];coef=np.linalg.lstsq(X,y,rcond=None)[0]
   for effect,row in [('additive',coef[1]),('dominance',coef[2])]:
    native,var,cov,coarse=row;res=native-var-cov-coarse;assert abs(res)<1e-10
    rows.append(dict(population=rep,block_width=width,locus=locus,marker=marker,effect=effect,native=native,variance=var,covariance=cov,coarse=coarse,identity_residual=res))
 return pd.DataFrame(rows)

def compare_frame(checks,label,new,old,keys,columns,atol=1e-7):
 a=new.sort_values(keys).reset_index(drop=True);b=old.sort_values(keys).reset_index(drop=True)
 assert a[keys].equals(b[keys]),(label,'row identifiers differ')
 check_array(checks,label,a[columns].to_numpy(),b[columns].to_numpy(),rtol=1e-7,atol=atol)

def run(available_only=False, validate_archive=False):
 cfg=json.loads((ROOT/'configs/coarse.json').read_text());store=Store('coarse',cfg,[Path(__file__),Path(parameter_prediction.__file__)]);checks={};allrows=[];alldec=[];allcoef=[];allbalance=[];fields=[];parameters=[];groups=[]
 if validate_archive:
  oldmapping=pd.read_csv(ROOT/'evidence/k-measurement-mechanism/mapping.csv');oldcoef=pd.read_csv(ROOT/'evidence/k-measurement-mechanism/coefficient_decomposition.csv');oldbalance=pd.read_csv(ROOT/'evidence/k-measurement-mechanism/balance.csv')
 reps=[p for p in cfg['populations'] if (ROOT/f'build/from_seed/development_{p:02}/completion.json').exists()] if available_only else cfg['populations']
 for rep in reps:
  ix,G,P,F=endpoint_population(rep);key=f'population_{rep:02}';out=store.out/key;out.mkdir(exist_ok=True)
  if not store.done(key):
   start=time.perf_counter();Y,balance,dec=acquire(rep,ix,P,F,cfg['widths']);lod,null,p,pg=map_acquisitions(G,Y,rep,cfg)
   names=[f'block_{w}' for w in cfg['widths']]+['native_rate','saturated_rate'];rows=[]
   for i,(l,m) in enumerate(zip(LOCI,MARKERS)):
    for j,name in enumerate(names):rows.append(dict(population=rep,measurement=name,locus=l,lod=lod[m,j],p=p[i,j],genome_only_p=pg[i,j],detected=bool(p[i,j]<=.05)))
   coef=coefficients(G,dec,rep,cfg)
   save_npz(out/'mapping.npz',measurements=Y,selected_indices=ix,lod=lod,permutation_maxima=null,adjusted_p=p)
   for df,name in [(balance,'balance'),(dec,'decomposition'),(pd.DataFrame(rows),'mapping'),(coef,'coefficients')]:df.to_csv(out/f'{name}.csv',index=False)
   store.record(key,[out/'mapping.npz',*[out/f'{s}.csv' for s in ['balance','decomposition','mapping','coefficients']]],start)
  rows=pd.read_csv(out/'mapping.csv');coef=pd.read_csv(out/'coefficients.csv');balance=pd.read_csv(out/'balance.csv');dec=pd.read_csv(out/'decomposition.csv')
  if validate_archive:
   compare_frame(checks,key+'_mapping',rows,oldmapping[oldmapping.population==rep],['population','measurement','locus'],['lod','p','genome_only_p'])
   compare_frame(checks,key+'_decisions',rows,oldmapping[oldmapping.population==rep],['population','measurement','locus'],['detected'],atol=0)
   compare_frame(checks,key+'_coefficients',coef,oldcoef[oldcoef.population==rep],['population','block_width','locus','effect'],['native','variance','covariance','coarse','identity_residual'])
   compare_frame(checks,key+'_balance',balance,oldbalance[oldbalance.population==rep],['population','individual_index'],['relative_V_balance','relative_U_balance','moment','rate','b','k'])
  allrows.append(rows);allcoef.append(coef);allbalance.append(balance);alldec.append(dec);fields.append(F);parameters.append(P);groups.extend([rep]*len(P));print('Completed coarse population',rep,flush=True)
 if available_only:
  write_json(store.out/'partial_validation.json',dict(status='partial',populations=reps,checks=checks));return
 for data,name in [(allrows,'mapping'),(allcoef,'coefficient_decomposition'),(allbalance,'balance'),(alldec,'decomposition')]:pd.concat(data,ignore_index=True).to_csv(store.out/f'{name}.csv',index=False)
 F=np.concatenate(fields);truth=np.log(np.concatenate(parameters));g=np.array(groups);predrows=[];alpharows=[]
 if validate_archive:
  old=pd.read_csv(ROOT/'evidence/coarse-graining/parameter_recovery.csv');old=old[old.model=='phenotype']
 for width in cfg['widths']:
  key=f'prediction_w{width}';path=store.out/f'prediction_w{width}.npz'
  if not store.done(key):
   start=time.perf_counter();X=parameter_prediction.descriptors(F,MASK,width);pred,chosen=parameter_prediction.outer_predictions(X,truth,g)
   save_npz(path,predicted=pred,truth=truth,population=g,chosen=np.array(chosen));store.record(key,[path],start)
  z=np.load(path);metrics=parameter_prediction.metrics(truth,z['predicted'],g,width,'phenotype');predrows.extend(metrics);alpharows.extend(dict(width=width,population=int(p),alpha=a) for p,a in z['chosen'])
  if validate_archive:
   compare_frame(checks,key,pd.DataFrame(metrics),old[old.width==width],['width','model','parameter'],['r2'],atol=1e-8);print('VALIDATED parameter refit width',width,flush=True)
 pd.DataFrame(predrows).to_csv(store.out/'parameter_recovery.csv',index=False);pd.DataFrame(alpharows).to_csv(store.out/'selected_alpha.csv',index=False)
 if validate_archive:
  write_json(store.out/'validation.json',dict(status='passed',populations=20,organisms=5000,checks=checks))
