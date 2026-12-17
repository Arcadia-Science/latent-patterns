"""Primary Dv confirmation and paired background intervention; no noise add-ons."""
from pathlib import Path
import csv,json,time
import numpy as np
from .common import ROOT,BASE,ENV_SD,sim,Store,save_npz,write_json,check_array,molecular_pair
from . import pair_mapping

def run(workers=3, validate_archive=False):
 cfg=json.loads((ROOT/'configs/dv.json').read_text());store=Store('dv',cfg,[Path(__file__),Path(pair_mapping.__file__)])
 pilot=ROOT/'build/from_seed/panels/independent_1_0/population.npz'
 if not pilot.exists():raise RuntimeError('Regenerate the panel pilot first: study_from_seed.py panels --population-only')
 z=np.load(pilot);y=z['measurements'][1][:,[2,10]];beta=float(np.linalg.lstsq(np.c_[np.ones(len(y)),y[:,0]],y[:,1],rcond=None)[0][1])
 write_json(store.out/'pilot_fit.json',{'beta':beta,'mean':y.mean(0).tolist(),'sd':y.std(0,ddof=1).tolist(),'source':'regenerated independent_1_0','genotype_used_in_fit':False})
 a=cfg['architecture'];B=np.array(a['B']);l=int(np.flatnonzero(B[:,5])[0]);marker=a['markers'][l];checks={};rows=[]
 if validate_archive:
  original=json.loads((ROOT/'evidence/dv-complementarity-mechanism/protocol.json').read_text());check_array(checks,'pilot_beta',beta,original['beta'],rtol=0,atol=1e-14)
 for experiment,seeds in [('fresh',cfg['fresh_seeds']),('background',cfg['background_seeds'])]:
  out=store.out/experiment;out.mkdir(exist_ok=True)
  for seed in seeds:
   key=f'{experiment}_{seed}';dest=out/f'{seed}.npz'
   if not store.done(key):
    start=time.perf_counter();G=sim.genome(cfg['n'],seed);x=G[:,a['markers']].astype(float)-1
    env=np.random.default_rng(np.random.SeedSequence([seed,1])).normal(size=(len(G),6))*ENV_SD
    scales=[1.] if experiment=='fresh' else cfg['background_scales'];params=[];ys=[];diags=[];cols=[];panels=[]
    for scale in scales:
     bb=B.copy();bb[:,cfg['background_columns_scaled']]*=scale
     P=np.exp(np.log(BASE)+x@bb+env);Y,diag=molecular_pair(P,seed,workers);params.append(P);ys.append(Y);diags.append(diag)
     off=len(cols);cols.extend([Y[:,0],Y[:,1],Y[:,1]-beta*Y[:,0]]);panels.extend([[off],[off+1],[off,off+1],[off+2]])
    lod,null,ranks,diagnostics=pair_mapping.mapping(G,np.stack(cols,axis=1),panels,[],cfg[f'{experiment}_permutation_seed'],cfg['permutations'],key)
    save_npz(dest,genotypes=G,parameters=np.stack(params),measurements=np.stack(ys),diagnostics=np.stack(diags),environment=env,lod=lod,null_maxima=null,ranks=ranks,seed=seed)
    write_json(dest.with_suffix('.checks.json'),diagnostics);store.record(key,[dest,dest.with_suffix('.checks.json')],start)
   z=np.load(dest)
   p=(1+(z['null_maxima'].max(1)[:,None]>=z['lod'][marker]).sum(0))/1000
   if validate_archive:
    if experiment=='fresh':
     old=np.load(ROOT/f'data/raw/dv-complementarity-mechanism/fresh/population_{seed}.npz');oldparams=old['parameters'][None];oldy=old['measurements'][None];olddiag=old['diagnostics'][None];oldlod=old['lod'][:,:4];oldnull=old['null_maxima'][:,:4]
    else:
     old=np.load(ROOT/f'data/raw/dv-masking-intervention/populations/{seed}.npz');oldparams=old['parameters'];oldy=old['measurements'];olddiag=old['diagnostics'];oldlod=old['lod'];oldnull=old['null_maxima']
    for name,new,ref in [('genotypes',z['genotypes'],old['genotypes']),('parameters',z['parameters'],oldparams),('measurements',z['measurements'],oldy),('diagnostics',z['diagnostics'],olddiag),('lod',z['lod'],oldlod),('permutation_maxima',z['null_maxima'],oldnull)]:check_array(checks,key+'_'+name,new,ref)
    op=(1+(oldnull.max(1)[:,None]>=oldlod[marker]).sum(0))/1000
    check_array(checks,key+'_primary_p',p,op,rtol=0,atol=0)
   scales=[1.] if experiment=='fresh' else cfg['background_scales']
   for j,scale in enumerate(scales):
    for t,test in enumerate(cfg['primary_tests']):rows.append(dict(experiment=experiment,seed=seed,scale=scale,test=test,lod=z['lod'][marker,j*4+t],p=p[j*4+t],detected=int(p[j*4+t]<=.05)))
   print('Completed',key,flush=True)
 with (store.out/'recovery.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 counts={}
 for row in rows:
  label=f"{row['experiment']}:scale{row['scale']}:{row['test']}";counts[label]=counts.get(label,0)+row['detected']
 if validate_archive:
  write_json(store.out/'validation.json',dict(status='passed',checks=checks,recovery_counts=counts))
