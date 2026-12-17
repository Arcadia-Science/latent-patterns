"""Only the manuscript's independent-effect random-panel experiment."""
from pathlib import Path
import json,time
import numpy as np
from .common import ROOT,BASE,ENV_SD,sim,Store,save_npz,write_json,check_array,panel_observations
from . import panel_mapping

def architecture_draws(cfg):
 # Consume the original RNG stream across all four families, then retain only
 # independent-effect architectures. No omitted-family populations are simulated.
 rng=np.random.default_rng(cfg['architecture_seed']);result=[];families=['independent','dense_pleiotropy','sparse_dominance','mixed_interaction']
 for draw in range(cfg['draws']):
  for family in families:
   lo,hi=cfg['genetic_sd_range'];sd=np.exp(rng.uniform(np.log(lo),np.log(hi),6));markers=(rng.choice(10,6,replace=False)*100+rng.integers(10,90,6)).tolist()
   B=np.zeros((6,6));D=np.zeros_like(B);C=np.zeros((3,6))
   if family=='independent':B[np.arange(6),rng.permutation(6)]=rng.choice([-1.,1.],6)
   elif family=='dense_pleiotropy':B=rng.normal(size=(6,6))
   elif family=='sparse_dominance':
    B=np.diag(rng.choice([-1.,1.],6));B[np.arange(6),(np.arange(6)+1)%6]=rng.normal(size=6);D=rng.normal(size=(6,6))*(B!=0)
   else:B=rng.normal(size=(6,6));C=rng.normal(size=(3,6))
   weights={'sparse_dominance':(.75,.25,0),'mixed_interaction':(.5,0,.5)}.get(family,(1,0,0))
   for A,var,w in [(B,.5,weights[0]),(D,.25,weights[1]),(C,.25,weights[2])]:
    if w:A*=sd*np.sqrt(w)/np.sqrt(var*np.sum(A*A,axis=0))
   if family=='independent':result.append(dict(name=f'{family}_{draw+1}',family=family,draw=draw+1,markers=markers,B=B.tolist(),D=D.tolist(),C=C.tolist(),genetic_log_sd=sd.tolist()))
 assert result==cfg['architectures'],'Architecture seed no longer reproduces frozen design'
 return result

def population(a,rep,cfg,workers):
 # Original validation bank interleaves four architecture families per draw.
 seed=cfg['population_seed_base']+100*((a['draw']-1)*4)+rep
 G=sim.genome(cfg['n'],seed);x=G[:,a['markers']].astype(float)-1;d=(x==0).astype(float)-.5
 pair=np.c_[x[:,0]*x[:,1],x[:,2]*x[:,3],x[:,4]*x[:,5]]
 latent=x@np.array(a['B'])+d@np.array(a['D'])+pair@np.array(a['C'])
 rng=np.random.default_rng(np.random.SeedSequence([seed,1]));P=np.exp(np.log(BASE)+latent+rng.normal(size=latent.shape)*ENV_SD)
 Y=panel_observations(P,seed,workers)
 return dict(genotypes=G,parameters=P,latent=latent,measurements=Y,seed=seed)

def map_population(data, architecture, orders, cfg):
    acquisition = {'ideal': 0, 'limited': 1}[cfg['acquisition']]
    lod, null, ranks, checks = panel_mapping.mapping(
        data['genotypes'], data['measurements'][acquisition], orders, cfg['sizes'],
        cfg['permutations'], cfg['permutation_seed'])
    causal = lod[architecture['markers']]
    counts = np.stack([(null >= row).sum(axis=0) for row in causal]).astype(np.uint16)
    return dict(causal_lod=causal, null_maxima=null, ranks=ranks, exceedances=counts), checks

def run(workers=3,only_population=False, validate_archive=False):
 cfg=json.loads((ROOT/'configs/panel_recovery.json').read_text());store=Store('panels',cfg,[Path(__file__),Path(panel_mapping.__file__)])
 aa=architecture_draws(cfg);write_json(store.out/'architectures.json',aa)
 rng=np.random.default_rng(cfg['ordering_seed']);orders=np.stack([rng.permutation(50) for _ in range(cfg['orderings'])]);np.save(store.out/'orderings.npy',orders)
 checks={}
 if validate_archive:
  check_array(checks,'orderings',orders,np.load(ROOT/'data/raw/panels/orderings.npy'),rtol=0,atol=0)
 for a in aa:
  for rep in range(cfg['replicates']):
   name=f"{a['name']}_{rep}";out=store.out/name;out.mkdir(exist_ok=True);dest=out/'population.npz'
   if not store.done(name+'_population'):
    start=time.perf_counter();save_npz(dest,**population(a,rep,cfg,workers));store.record(name+'_population',[dest],start)
   z=np.load(dest)
   if validate_archive:
    old=np.load(ROOT/f'data/raw/panels/{name}/population.npz')
    for key in ['genotypes','parameters','measurements']:check_array(checks,name+'_'+key,z[key],old[key])
   print('REGENERATED',name,flush=True)
   if only_population:continue
   curve=out/'curve.npz'
   if not store.done(name+'_curve'):
    start=time.perf_counter();scan,diag=map_population(z,a,orders,cfg)
    save_npz(curve,**scan);write_json(out/'mapping_checks.json',diag);store.record(name+'_curve',[curve,out/'mapping_checks.json'],start)
   if validate_archive:
    with np.load(curve) as result, np.load(ROOT/f'evidence/panels/ideal/{name}.npz') as ref:
     for key in ['exceedances','ranks']:check_array(checks,name+'_'+key,result[key],ref[key],rtol=0,atol=0)
   print('Completed panel curve',name,flush=True)
 if validate_archive:
  write_json(store.out/('population_validation.json' if only_population else 'validation.json'),dict(status='passed',checks=checks))
