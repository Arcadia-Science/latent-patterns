"""Locked extension of panel-size and complementarity pilots to 24 populations.
Reuse frozen mapping implementations; retain causal-marker scores and all null
maxima rather than redundant full genome scans. Each mapping still scans all
1000 markers to obtain its permutation maximum.
"""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import sys,json,hashlib,time,importlib.util,concurrent.futures,argparse
import numpy as np
ROOT=Path(__file__).resolve().parents[3];OUT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'outputs/panel-size-recovery-pilot/code'))
import panel_curve as P
spec=importlib.util.spec_from_file_location('complementarity_engine',ROOT/'outputs/assay-complementarity-pilot/code/run.py');A=importlib.util.module_from_spec(spec);spec.loader.exec_module(A)
BANK=ROOT/'outputs/bayesian-panel-design-v1';CURVE=ROOT/'outputs/panel-size-recovery-pilot';COMP=ROOT/'outputs/assay-complementarity-pilot'
def read(p):return json.loads(Path(p).read_text())
def dump(p,x):Path(p).write_text(json.dumps(x,indent=2)+'\n')
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def initialize():
 if (OUT/'protocol.json').exists():return
 aa=read(BANK/'validation_architectures.json');cp=read(CURVE/'protocol.json');pp=read(COMP/'panels.json')
 paths=[Path(__file__),Path(P.__file__),Path(P.__file__).with_name('nested_score.c'),Path(P.__file__).with_name('nested_score.dylib'),Path(A.__file__),Path(A.__file__).with_name('score.c'),Path(A.__file__).with_name('score.dylib'),BANK/'validation_architectures.json',CURVE/'orderings.npy',COMP/'panels.json']
 cfg=dict(question='How do panel-size recovery, singleton redundancy, pair complementarity and matched assay dependence generalize across saved genetic architectures and population replicates?',scenario='limited',n=250,architecture_count=12,populations_per_architecture=2,population_count=24,panel_sizes=cp['panel_sizes'],orderings=200,permutations=999,permutation_seed=cp['permutation_seed'],alpha=.05,names=cp['names'],families=['independent','dense_pleiotropy','sparse_dominance','mixed_interaction'],architectures=aa,
  design='Use the entire saved validation bank. Same 200 measurement orderings and same genotype-permutation seed in every case. All50 definitions included. No fixed baseline. All1275 singleton/pair panels and7050 matched deletions per population; frozen pilot definitions.',
  pilot_reuse='independent_1 replicate0 is the existing pilot and is reused after hash verification. The other23 population analyses are new. Only11 architecture instances are new relative to that pilot; the second population of independent_1 repeats its architecture.',
  calibration='Panel-specific genome-wide permutation maximum; p=(1+exceedances)/1000<=.05. Joint-only means pair passes but neither singleton passes. Sensitivity requires these same primary joint-only pairs also pass genome+all1275-panel maximum. No assay-family adjustment for all deletions, no strong-FWER claim, no genetic-interaction test.',
  reporting='First average over random panels within population, then population replicates within architecture. Families have3 independent architecture instances each. Uncertainty resamples architectures within family, not loci, panels or population replicates as independent architecture draws. Show architecture-level variation explicitly. Mixed-interaction architecture is still evaluated by MARGINAL additive+dominance mapping.',
  pair_reproducibility='At a fixed causal marker within an architecture, a complementary pair reproduces if it is primary joint-only in both population replicates; report a stronger version where its pair association also passes the whole singleton/pair family correction in both. Across pleiotropic architectures, do not equate arbitrary locus numbers or assign a locus to a single parameter.',
  pilot_hypotheses='Freeze the18 pilot Dv primary-joint-only pairs surviving assay-family correction. Evaluate the Dv locus in the independent-effects architecture family only: separate same-architecture replicate1 from independent_2/3, with both replicates. Also check U-expression dependence of the a locus in that family. Other families have pleiotropic effects, so are assessed by architecture-level summaries rather than relabeled Dv/a loci.',
  scope='Previously simulated bank, illustrative effect-size and architecture prior, one sample size and one assay scenario. Only3 architecture draws per family. This is an exploratory extension with fixed analysis definitions, not24 independent architecture validations. Assay controls and production-driver proxy limitations remain.',
  source_hashes={str(p.resolve()):digest(p) for p in paths},population_hashes={f'{a["name"]}_{r}':digest(BANK/'validation'/f'{a["name"]}_{r}.npz') for a in aa for r in [0,1]})
 import pandas as pd
 pairs=pd.read_csv(COMP/'pair_tests.csv');fixed=pairs[(pairs.locus=='Dv')&pairs.primary_joint_only_survives_family]
 cfg['fixed_Dv_pairs']=fixed[['assay_a_id','assay_b_id','assay_a','assay_b']].to_dict('records');assert len(cfg['fixed_Dv_pairs'])==18
 dump(OUT/'protocol.json',cfg);(OUT/'populations').mkdir(exist_ok=True)

def verify():
 cfg=read(OUT/'protocol.json')
 for f,h in cfg['source_hashes'].items():assert digest(f)==h,(f,'changed')
 return cfg

def save_result(dest,lod,null,ranks,markers,checks,causal_already=False):
 np.savez_compressed(dest,causal_lod=lod if causal_already else lod[markers],null_maxima=null,ranks=ranks)
 dump(dest.with_suffix('.checks.json'),checks)

def one(task):
 a,rep=task;cfg=verify();name=f'{a["name"]}_{rep}';out=OUT/'populations'/name;out.mkdir(exist_ok=True);start=time.time()
 pop=BANK/'validation'/f'{name}.npz';assert digest(pop)==cfg['population_hashes'][name]
 data=np.load(pop);G=data['genotypes'];Y=data['measurements'][1];markers=a['markers'];orders=np.load(CURVE/'orderings.npy');ps=read(COMP/'panels.json')
 print('START',name,flush=True)
 if name=='independent_1_0':
  # Reuse exact pilot results, retaining its observed outcome as a visible part
  # of the extension rather than calling it a new independent confirmation.
  for old,dest in [(CURVE/'mapping.npz',out/'curve.npz'),(COMP/'singletons_pairs.npz',out/'pairs.npz'),(COMP/'removals.npz',out/'removals.npz')]:
   if dest.exists():continue
   z=np.load(old);save_result(dest,z['lod'],z['null_maxima'],z['ranks'],markers,{'reused_pilot':str(old),'source_sha256':digest(old)})
 else:
  if not (out/'curve.npz').exists():
   lod,null,ranks,checks=P.mapping(G,Y,orders,cfg['panel_sizes'],cfg['permutations'],cfg['permutation_seed'],out)
   save_result(out/'curve.npz',lod,null,ranks,markers,checks);del lod,null,ranks
  if not (out/'pairs.npz').exists():
   lod,null,ranks,checks=A.mapping(G,Y,ps['small'],[],cfg['permutation_seed'],cfg['permutations'],name+' pairs')
   save_result(out/'pairs.npz',lod,null,ranks,markers,checks);del lod,null,ranks
  if not (out/'removals.npz').exists():
   lod,null,ranks,checks=A.mapping(G,Y,ps['parents'],ps['children'],cfg['permutation_seed'],cfg['permutations'],name+' removals')
   curve=np.load(out/'curve.npz');loerr=nuerr=0.
   for j,md in enumerate(ps['parent_metadata']):
    c,k=md['ordering']-1,md['source_size_index'];loerr=max(loerr,float(np.max(abs(lod[markers,j]-curve['causal_lod'][:,c,k]))));nuerr=max(nuerr,float(np.max(abs(null[:,j]-curve['null_maxima'][:,c,k]))))
   assert loerr<1e-6 and nuerr<1e-6,(loerr,nuerr)
   checks.update(parent_causal_LOD_error=loerr,parent_null_error=nuerr)
   save_result(out/'removals.npz',lod,null,ranks,markers,checks);del lod,null,ranks
 dump(out/'complete.json',dict(architecture=a['name'],family=a['family'],draw=a['draw'],replicate=rep,seconds=time.time()-start,reused_pilot=name=='independent_1_0'))
 print('COMPLETE',name,round(time.time()-start,1),flush=True)
 return name

def main():
 p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=2);args=p.parse_args();initialize();cfg=verify()
 tasks=[(a,r) for a in cfg['architectures'] for r in [0,1]]
 import multiprocessing as mp
 with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers,mp_context=mp.get_context('spawn'),max_tasks_per_child=1) as ex:
  futures={ex.submit(one,t):t for t in tasks}
  for fut in concurrent.futures.as_completed(futures):print('FINISHED CASE',fut.result(),flush=True)
 print('ALL COMPLETE',flush=True)
if __name__=='__main__':main()
