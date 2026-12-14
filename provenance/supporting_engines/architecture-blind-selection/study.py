"""Architecture-blind shared-panel selection. Stages preserve design/test separation."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import sys,json,time,hashlib
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[3];OUT=ROOT/'outputs/architecture-blind-selection'
sys.path.insert(0,str(ROOT/'outputs/imperfect-knowledge/code'))
import experiment as I
T=I.T;NAMES=T.NAMES;BASELINE=T.BASELINE;BASE=T.BASE;SCENARIOS=T.SCENARIOS
EXCLUDE=['linear_u_reflectance','optical_cv_1','shuffled_moran1','shuffled_optical_cv','shuffled_mean_blue']
CAND=[j for j in T.CANDIDATES if NAMES[j] not in EXCLUDE]
WIDTHS={'broad':.4,'narrow':.2};BUDGETS=[0,1,2,4];SEED=2028101600;N_DESIGN=1024;REPEATS=3
VAL_SEEDS=list(range(2028101701,2028101711));PERMS=999;ENV_SD=np.array([.04,.015,.005,.005,.005,.005])
FAMILIES=['independent','dense_pleiotropy','sparse_dominance','mixed_interaction']
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,v):Path(p).write_text(json.dumps(v,indent=2))
def initialize():
 if (OUT/'protocol.json').exists():return
 sources=[Path(__file__),ROOT/'outputs/imperfect-knowledge/code/experiment.py',ROOT/'outputs/imperfect-knowledge/code/assumed_solver.c',ROOT/'outputs/imperfect-knowledge/code/assumed_panel.py',ROOT/'outputs/assay-transfer/code/run.py',*[T.SOURCE/x for x in ['simulate_population.py','measurement_benchmark.py','panel.py','rd_solver.c']]]
 protocol=dict(question='Can panels selected to preserve biological parameter information recover unknown genetic effects?',primary={'n':250,'additional_measurements':2,'prior':'broad'},secondary={'n':125,'budgets':[1,4],'prior':'narrow'},design=dict(states=N_DESIGN,repeats=REPEATS,seed=SEED,log_uniform_half_widths=WIDTHS,parameters=['a','b','k','mu','Du','Dv'],nuisance_log_sd=ENV_SD.tolist(),selection='5-fold cross-validated quadratic ridge prediction of six equally standardized latent log-parameters; group all repeated developments of a state into the same fold. Fixed ridge penalty .01 per training observation. Greedy joint-panel forward selection. No genomes, causal effects or loci enter this stage. Uniform log ranges are biological priors, not claims of no prior knowledge.'),validation=dict(families=FAMILIES,draws_per_family=2,populations_per_architecture=10,n=250,seeds=VAL_SEEDS,architecture_seed=2028101650,description='Architecture instances are generated only after blind panels are locked. Six unlinked causal loci, random locations/signs/parameter directions. Per-parameter genetic log SD drawn log-uniformly from .025 to .20, shared across families within each architecture draw. New mean genetic coefficients and initial/environment/noise realizations.'),baseline=[NAMES[j] for j in BASELINE],candidates=[NAMES[j] for j in CAND],budgets=BUDGETS,comparators={'random':'10 fixed uniform random nested panel chains, identical across scenarios/architectures. Average recovery across chains; selection fixed before architectures.','informed':'Equal-budget shared panels selected separately for each new architecture using 128 independent design genomes and simulator-predicted counterfactual 0/1/2 means at its six known causal markers. Greedy maximize mean F2-weighted between-genotype signal in the jointly whitened panel. An informed reference, not an optimum or calibrated-power oracle.'},mapping='Marginal additive+dominance Wilks LOD across 1000 markers. 999 shared row permutations. Calibrate maxima separately for each budget across all compared panels, both assay scenarios and all markers. Budgets and sample sizes are separate significance families; only n250/budget2/broad is primary. Also retain cross-budget global maxima. Exact causal-marker detection, not peak localization. Global-null rather than guaranteed strong FWER under arbitrary alternatives.',checks='Direct regression for each map; numerical step check and independent-genome global-null checks. Preserve frozen original50 definitions. Simulation adapter uses original K=0 law and documented positivity retries.',scope='All choices informed by the six-parameter developmental mechanism and a specified assay/noise model. Unknown mechanisms, acquisition-cost optimization and model-free selection are not tested. Shared panels replace target-specific panels. Parameter prediction score is neither MI nor genetic information. Only 2 architecture draws per family.',hashes={str(p.relative_to(ROOT)):digest(p) for p in sources})
 dump(OUT/'protocol.json',protocol)
def verify():
 p=json.loads((OUT/'protocol.json').read_text())
 for f,h in p['hashes'].items():assert digest(ROOT/f)==h,(f,'changed')
 return p

def measure(latent,seed):
 rng=np.random.default_rng(np.random.SeedSequence([seed,1]));logp=np.log(BASE)+latent+rng.normal(size=latent.shape)*ENV_SD
 P=np.exp(logp);expression=P[:,:2]/BASE[:2]
 Y,diag=I.simulated_measurements(P,expression,seed,0.)
 return P,Y,diag

def design_one(prior):
 dest=OUT/'design'/f'{prior}.npz'
 if dest.exists():return
 rng=np.random.default_rng(np.random.SeedSequence([SEED,11]));latent=rng.uniform(-1,1,(N_DESIGN,6))*WIDTHS[prior]
 ys=[];diags=[]
 for r in range(REPEATS):
  _,y,diag=measure(latent,SEED+10+r);ys.append(y);diags.append(diag);print('BIOLOGICAL DESIGN',prior,r+1,flush=True)
 np.savez_compressed(dest,latent=latent,measurements=np.stack(ys),diagnostics=json.dumps(diags))

def prediction_scorer(latent,Y):
 # Repeated developments are independent noisy observations, not averaged assays.
 # Fold grouping prevents a developmental replicate appearing in both train/test.
 R,S,N,F=Y.shape;assert S==2
 target=np.tile(latent/(latent.std(0,ddof=0)),(R,1));fold=np.tile(np.random.default_rng(SEED+88).permutation(N)%5,R)
 cache={}
 def score(s,cols):
  cols=tuple(sorted(cols));key=(s,cols)
  if key in cache:return cache[key]
  raw=Y[:,s].reshape(R*N,F)[:,cols];sqerror=np.zeros(6);denom=0
  for f in range(5):
   train=fold!=f;test=~train;x=raw[train];z=raw[test];mu=x.mean(0);sd=x.std(0);sd[sd<1e-10]=1
   x=(x-mu)/sd;z=(z-mu)/sd
   def features(v):
    return np.c_[v,*[v[:,a]*v[:,b] for a in range(v.shape[1]) for b in range(a,v.shape[1])]]
   x=features(x);z=features(z);mu=x.mean(0);sd=x.std(0);sd[sd<1e-10]=1;x=(x-mu)/sd;z=(z-mu)/sd
   ym=target[train].mean(0);coef=np.linalg.solve(x.T@x+.01*len(x)*np.eye(x.shape[1]),x.T@(target[train]-ym))
   sqerror+=np.sum((target[test]-(z@coef+ym))**2,axis=0);denom+=test.sum()
  per=1-sqerror/denom;cache[key]=(float(per.mean()),per)
  return cache[key]
 return score

def choose_blind():
 if (OUT/'blind_lock.json').exists():raise RuntimeError('Blind panels already locked.')
 rows=[];choices=[];curves=[]
 for prior in WIDTHS:
  z=np.load(OUT/'design'/f'{prior}.npz');score=prediction_scorer(z['latent'],z['measurements'])
  for s,scenario in enumerate(SCENARIOS):
   chosen=[];v,per=score(s,BASELINE);curves.append(dict(prior=prior,scenario=scenario,budget=0,score=v,per_parameter=per.tolist()))
   for b in range(1,5):
    options=[]
    for j in CAND:
     if j in chosen:continue
     v,per=score(s,BASELINE+chosen+[j]);options.append((v,j,per));rows.append(dict(prior=prior,scenario=scenario,budget=b,candidate=NAMES[j],score=v))
    v,j,per=max(options,key=lambda t:(t[0],-t[1]));chosen.append(j)
    curves.append(dict(prior=prior,scenario=scenario,budget=b,score=v,per_parameter=per.tolist()))
    if b in BUDGETS:choices.append(dict(prior=prior,scenario=scenario,budget=b,indices=chosen.copy(),measurements=[NAMES[i] for i in chosen],cv_score=v))
    print('BLIND SELECT',prior,scenario,b,[NAMES[i] for i in chosen],round(v,4),flush=True)
 random=[];rng=np.random.default_rng(SEED+91)
 for j in range(10):random.append(rng.permutation(CAND)[:4].tolist())
 pd.DataFrame(rows).to_csv(OUT/'blind_candidate_scores.csv',index=False)
 pd.DataFrame(curves).to_json(OUT/'parameter_prediction_scores.json',orient='records',indent=2)
 dump(OUT/'blind_lock.json',dict(protocol_sha256=digest(OUT/'protocol.json'),choices=choices,random_chains=random,design_hashes={p.name:digest(p) for p in sorted((OUT/'design').glob('*.npz'))},scores_sha256=digest(OUT/'blind_candidate_scores.csv')))
 print('BLIND PANELS LOCKED',flush=True)

def design():
 initialize();verify()
 for prior in WIDTHS:design_one(prior)
 choose_blind()

def architectures():
 verify();assert (OUT/'blind_lock.json').exists();dest=OUT/'architectures.json'
 if dest.exists():return json.loads(dest.read_text())['architectures']
 rng=np.random.default_rng(2028101650);out=[]
 for draw in range(2):
  sd=np.exp(rng.uniform(np.log(.025),np.log(.20),6))
  for family in FAMILIES:
   chrom=rng.choice(10,6,replace=False);markers=(chrom*100+rng.integers(10,90,6)).tolist()
   B=np.zeros((6,6));D=np.zeros_like(B);C=np.zeros((3,6))
   if family=='independent':B[np.arange(6),rng.permutation(6)]=rng.choice([-1.,1.],6)
   elif family=='dense_pleiotropy':B=rng.normal(size=(6,6))
   elif family=='sparse_dominance':
    B=np.diag(rng.choice([-1.,1.],6));B[np.arange(6),(np.arange(6)+1)%6]=rng.normal(size=6)
    D=rng.normal(size=(6,6))*(B!=0)
   else:
    B=rng.normal(size=(6,6));C=rng.normal(size=(3,6))
   # The F2 additive, centered dominance and disjoint-pair products have
   # variances .5, .25 and .25, and are mutually uncorrelated here.
   weights={'sparse_dominance':(.75,.25,0),'mixed_interaction':(.5,0,.5)}.get(family,(1,0,0))
   for A,var,w in [(B,.5,weights[0]),(D,.25,weights[1]),(C,.25,weights[2])]:
    if w:A*=sd*np.sqrt(w)/np.sqrt(var*np.sum(A*A,axis=0))
   name=f'{family}_{draw+1}'
   out.append(dict(name=name,family=family,draw=draw+1,markers=markers,B=B.tolist(),D=D.tolist(),C=C.tolist(),genetic_log_sd=sd.tolist()))
 dump(dest,dict(blind_lock_sha256=digest(OUT/'blind_lock.json'),architectures=out));return out

def genetic_latent(G,a):
 x=G[:,a['markers']].astype(float)-1;d=(x==0).astype(float)-.5
 pair=np.c_[x[:,0]*x[:,1],x[:,2]*x[:,3],x[:,4]*x[:,5]]
 return x@np.array(a['B'])+d@np.array(a['D'])+pair@np.array(a['C'])

def informed_one(a):
 path=OUT/'informed'/f"{a['name']}.npz"
 if path.exists():return
 seed=2028101680+a['draw'];G=T.genome(128,seed);_,Y,diag=measure(genetic_latent(G,a),seed);means=[]
 for marker in a['markers']:
  m=[]
  for dose in [0,1,2]:
   g=G.copy();g[:,marker]=dose;_,y,_=measure(genetic_latent(g,a),seed);m.append(y.mean(1))
  means.append(np.stack(m,axis=1))
  print('INFORMED DESIGN',a['name'],marker,flush=True)
 np.savez_compressed(path,measurements=Y,means=np.stack(means))

def informed_score(Y,M,cols):
 x=Y[:,cols];sd=x.std(0);sd[sd<1e-10]=1;x=(x-x.mean(0))/sd
 _,s,v=np.linalg.svd(x,full_matrices=False);keep=s>s[0]*1e-8
 wh=v[keep].T*np.sqrt(len(x))/s[keep]
 m=M[:,:,cols];m=m-np.sum(m*np.array([.25,.5,.25])[None,:,None],axis=1,keepdims=True)
 w=(m/sd)@wh
 return float(np.mean(np.sum(np.sum(w*w,axis=2)*[.25,.5,.25],axis=1)))

def informed():
 aa=architectures()
 import multiprocessing as mp
 with mp.get_context('spawn').Pool(2,maxtasksperchild=1) as pool:pool.map(informed_one,aa,chunksize=1)
 choices=[]
 for a in aa:
  z=np.load(OUT/'informed'/f"{a['name']}.npz")
  for s,scenario in enumerate(SCENARIOS):
   selected=[]
   for b in range(1,5):
    scores=[(informed_score(z['measurements'][s],z['means'][:,s],BASELINE+selected+[j]),j) for j in CAND if j not in selected]
    score,j=max(scores,key=lambda v:(v[0],-v[1]));selected.append(j)
    if b in BUDGETS:choices.append(dict(architecture=a['name'],scenario=scenario,budget=b,indices=selected.copy(),measurements=[NAMES[i] for i in selected],score=score))
 dump(OUT/'informed_lock.json',dict(architectures_sha256=digest(OUT/'architectures.json'),blind_lock_sha256=digest(OUT/'blind_lock.json'),choices=choices,design_hashes={p.name:digest(p) for p in (OUT/'informed').glob('*.npz')}))
 print('INFORMED SHARED PANELS LOCKED',flush=True)

def panel_specs(arch):
 blind=json.loads((OUT/'blind_lock.json').read_text());informed=json.loads((OUT/'informed_lock.json').read_text());out=[]
 for scenario in SCENARIOS:
  out.append(dict(scenario=scenario,budget=0,method='baseline',indices=BASELINE.copy()))
  for b in BUDGETS[1:]:
   for prior in WIDTHS:
    c=next(c for c in blind['choices'] if c['prior']==prior and c['scenario']==scenario and c['budget']==b)
    out.append(dict(scenario=scenario,budget=b,method='blind_'+prior,indices=BASELINE+c['indices']))
   c=next(c for c in informed['choices'] if c['architecture']==arch and c['scenario']==scenario and c['budget']==b)
   out.append(dict(scenario=scenario,budget=b,method='informed',indices=BASELINE+c['indices']))
   for i,chain in enumerate(blind['random_chains']):out.append(dict(scenario=scenario,budget=b,method=f'random_{i:02}',indices=BASELINE+chain[:b]))
 return out

def mapping(G,Y,spec,seed):
 n=len(G);Q=T.marker_basis(G);parts=[];ranks=[];coefficients=[];column_ids=[]
 raw=[]
 for ys in Y:
  z=ys-ys.mean(0);sd=z.std(0);sd[sd<1e-10]=1;raw.append(z/sd)
 W=np.ascontiguousarray(np.c_[*raw])
 for q in spec:
  ids=np.array(q['indices'])+50*SCENARIOS.index(q['scenario']);x=W[:,ids]
  u,s,vh=np.linalg.svd(x,full_matrices=False);rank=int(np.sum(s>s[0]*1e-8));assert rank>=2
  parts.append(u[:,:rank]);ranks.append(rank)
  coef=np.zeros((6,6));coef[:len(ids),:rank]=vh[:rank].T/s[:rank];coefficients.append(coef)
  padded=np.zeros(6,dtype=int);padded[:len(ids)]=ids;column_ids.append(padded)
 coefficients=np.array(coefficients);column_ids=np.array(column_ids)
 def score(w):
  v=Q@w
  a=np.einsum('mpi,pij->mpj',v[:1000,column_ids],coefficients,optimize=True)
  d=np.einsum('mpi,pij->mpj',v[1000:,column_ids],coefficients,optimize=True)
  aa=np.sum(a*a,axis=2);dd=np.sum(d*d,axis=2);ad=np.sum(a*d,axis=2)
  return -.5*n*np.log10(np.maximum((1-aa)*(1-dd)-ad*ad,1e-15))
 lod=score(W);errors=[]
 for j in [0,1,3,27,39,40,79]:
  for marker in [29,149,449,834]:
   D=np.c_[np.ones(n),G[:,marker]-1,G[:,marker]==1];z=parts[j];r=z-D@np.linalg.lstsq(D,z,rcond=None)[0];direct=-.5*n*np.linalg.slogdet(r.T@r)[1]/np.log(10);errors.append(abs(direct-lod[marker,j]))
 assert max(errors)<1e-6,max(errors)
 null=np.empty((PERMS,4));rng=np.random.default_rng(np.random.SeedSequence([seed,99]));groups=[np.array([i for i,q in enumerate(spec) if q['budget']==b]) for b in BUDGETS]
 for k in range(PERMS):
  v=score(W[rng.permutation(n)])
  null[k]=[v[:,ix].max() for ix in groups]
 return lod,null,np.array(ranks),max(errors)

def validate_one(task):
 a,rep,seed=task;start=time.time();name=a['name'];path=OUT/'populations'/f'{name}_{rep:02}.npz'
 if not path.exists():
  G=T.genome(250,seed);P,Y,diag=measure(genetic_latent(G,a),seed);np.savez_compressed(path,genotypes=G,parameters=P,measurements=Y,seed=seed,diagnostics=json.dumps(diag))
 z=np.load(path);spec=panel_specs(name)
 for n in [125,250]:
  dest=OUT/'populations'/f'{name}_{rep:02}_mapping_n{n}.npz'
  if dest.exists():continue
  lod,null,ranks,error=mapping(z['genotypes'][:n],z['measurements'][:,:n],spec,seed)
  np.savez_compressed(dest,lod=lod,null_maxima=null,ranks=ranks,OLS_error=error)
 print('VALIDATED',name,rep,round(time.time()-start,1),flush=True)

def validate():
 verify();aa=architectures();lock=json.loads((OUT/'informed_lock.json').read_text());assert lock['blind_lock_sha256']==digest(OUT/'blind_lock.json');assert lock['architectures_sha256']==digest(OUT/'architectures.json')
 import multiprocessing as mp
 tasks=[(a,rep,seed) for rep,seed in enumerate(VAL_SEEDS,1) for a in aa]
 with mp.get_context('spawn').Pool(2,maxtasksperchild=1) as pool:pool.map(validate_one,tasks,chunksize=1)

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('stage',choices=['initialize','design','informed','validate']);args=p.parse_args();globals()[args.stage]()
