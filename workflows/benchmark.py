"""Original benchmark, preserving four-stop fields, dense history and manuscript 50-measurement calibration."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json,time,csv
import numpy as np
from .benchmark_calibration import column_indices, paper_scan
from . import benchmark_calibration
from .common import ROOT,MASK,NBR,NC,sim,solver,Store,save_npz,write_json,check_array,marker_basis,observe,extended,TIMES,NAMES

def run(workers=3, validate_archive=False):
 cfg=json.loads((ROOT/'configs/benchmark.json').read_text());store=Store('benchmark',cfg,[Path(__file__),Path(benchmark_calibration.__file__)]);seed=cfg['seed'];n=cfg['n'];checks={};fn=solver()
 measurements=store.out/'measurements.npz';fields_path=store.out/'spatial_fields.npz';examples_path=store.out/'six_example_trajectories.npz'
 if not store.done('measurements'):
  start=time.perf_counter();G=sim.genome(n,seed);P,E=sim.parameters(G,seed);times=np.array(cfg['original_solver_stops'],float);dense=np.array(cfg['history_ages'],float)
  F=np.full((n,4,2,40,40),np.nan,np.float32);end=np.empty((n,2,NC));history=np.empty((n,len(dense)));examples=np.empty((6,25,2,NC),np.float32)
  def one(i):
   p=np.r_[P[i],0.].astype(float);u=(p[0]+p[1])/p[3];v=p[1]/(p[2]*u*u);rng=np.random.default_rng(np.random.SeedSequence([seed,2,i,0]));init=np.array([u,v])[:,None]*(1+rng.uniform(-.02,.02,(2,NC)))
   f=np.empty((4,2,NC));h=np.empty((25,2,NC));assert fn(NC,NBR,p,init,4,times,1.,f)==0;assert fn(NC,NBR,p,init,25,dense,1.,h)==0
   hu=h.astype(np.float32)[:,0].astype(float)
   return f,hu.std(1)/hu.mean(1),h.astype(np.float32) if i in cfg['example_indices'] else None
  with ThreadPoolExecutor(max_workers=workers) as pool:
   for i,(f,h,example) in enumerate(pool.map(one,range(n))):
    F[i][:,:,MASK]=f.astype(np.float32);end[i]=f[-1];history[i]=h
    if example is not None:examples[cfg['example_indices'].index(i)]=example
  base,_=observe(F,MASK,E,history,seed);A=np.empty((n,2,len(TIMES),2,NC))
  def pulse(i):
   p=np.r_[P[i],0.].astype(float);out=np.empty((2,len(TIMES),2,NC));delta=.05*end[i,1].mean()
   for b in range(2):
    state=end[i].copy();state[1]+=b*delta;assert fn(NC,NBR,p,state,len(TIMES),TIMES,.05,out[b])==0
   return out
  with ThreadPoolExecutor(max_workers=workers) as pool:
   for i,a in enumerate(pool.map(pulse,range(n))):A[i]=a
  ext=extended(A,P,MASK,cfg['extension_noise_seed'],492108)
  control=['control_V_depletion05','control_U_change1','control_field_change1','control_field_change5'];derived=['k_balance','k_dynamic','k_pulse'];extra=NAMES[37:]+control+derived+['standardized_assay']
  names=NAMES[:37]+['ideal_'+s for s in extra]+['limited_'+s for s in extra]
  Y=np.c_[base,ext['ideal'],ext['control_ideal'],ext['derived_ideal'],ext['assay'],ext['limited'],ext['control_limited'],ext['derived_limited'],ext['assay_limited']]
  save_npz(measurements,measurements=Y,names=np.array(names),genotypes=G,parameters=P,baseline=base,ideal=ext['ideal'],limited=ext['limited'])
  save_npz(fields_path,fields=F,mask=MASK,times=times,individual_ids=np.array([f'F2_{i+1:04}' for i in range(n)]))
  save_npz(examples_path,fields=examples,individual_ids=np.array([f'F2_{i+1:04}' for i in cfg['example_indices']]),times=dense,mask=MASK)
  with (store.out/'extended50_ideal.csv').open('w',newline='') as f:
   w=csv.writer(f);w.writerow(['individual_id',*NAMES]);w.writerows([f'F2_{i+1:04}',*row] for i,row in enumerate(np.c_[base,ext['ideal']]))
  store.record('measurements',[measurements,fields_path,examples_path,store.out/'extended50_ideal.csv'],start)
 z=np.load(measurements)
 if validate_archive:
  old=np.load(ROOT/'data/raw/benchmark/measurements.npz')
  assert np.array_equal(z['names'],old['names'])
  for key in ['genotypes','parameters','measurements']:check_array(checks,key,z[key],old[key])
  check_array(checks,'original_fields',np.load(fields_path)['fields'],np.load(ROOT/'data/raw/benchmark/spatial_fields.npz')['fields'])
  check_array(checks,'six_example_trajectories',np.load(examples_path)['fields'],np.load(ROOT/'data/raw/benchmark/six_example_trajectories.npz')['fields'])
 dest=store.out/'mapping.npz'
 if not store.done('mapping'):
  start=time.perf_counter();G=z['genotypes'];Y=z['measurements'][:,column_indices(z['names'],NAMES)];keep=Y.std(0)>1e-10;Z=Y[:,keep];Z=(Z-Z.mean(0))/np.sqrt(np.sum((Z-Z.mean(0))**2,axis=0));Q=marker_basis(G)
  assert len(keep)==cfg['calibration_columns'] and keep.sum()==cfg['nonconstant_columns']
  def score(x):
   d=Q@x;s=d[:1000]**2+d[1000:]**2;return -.5*n*np.log10(np.maximum(1-s,1e-15))
  obs=score(Z);rng=np.random.default_rng(cfg['permutation_seed']);null=np.array([score(Z[rng.permutation(n)]).max(0) for _ in range(cfg['permutations'])]);lod=np.full((1000,Y.shape[1]),np.nan);lod[:,keep]=obs;thr=np.quantile(null.max(1),.95)
  save_npz(dest,lod=lod,names=np.array(NAMES),permutation_maxima=null,variable=keep,joint_threshold=thr,per_trait_threshold=np.quantile(null,.95,axis=0));store.record('mapping',[dest],start)
 if validate_archive:
  z=np.load(dest);old=paper_scan(np.load(ROOT/'data/raw/benchmark/mapping.npz'),NAMES)
  for key in ['lod','permutation_maxima','joint_threshold']:check_array(checks,key,z[key],old[key],rtol=1e-7,atol=1e-7)
  for data,label in [(z,'new'),(old,'old')]:
   l=data['lod'][[29,239,449,659,834,964]];pv=(1+(data['permutation_maxima'].max(1)[:,None,None]>=l[None]).sum(0))/1000;pv[~np.isfinite(l)]=1
   if label=='new':pnew=pv
   else:check_array(checks,'causal_p_values',pnew,pv,rtol=0,atol=0)
  write_json(store.out/'validation.json',dict(status='passed',checks=checks));print('VALIDATED benchmark and 50-measurement calibration family.',flush=True)
