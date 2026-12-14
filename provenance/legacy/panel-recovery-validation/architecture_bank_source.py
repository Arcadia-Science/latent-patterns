"""Prior-predictive measurement-panel design, v1.

A finite Monte Carlo decision analysis, NOT posterior genetic inference.
Uses the frozen simulator and 50 assay definitions. Stage ordering prevents
validation outcomes from influencing panel selection. All LOD tests remain
frequentist. See protocol.json for inferential scope and assumptions.
"""
import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
from pathlib import Path
import sys,json,hashlib,time,argparse
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'outputs/architecture-blind-selection/code'))
import study as S
import fast_mapping as F
OUT=Path(__file__).resolve().parents[1]
FAMILIES=S.FAMILIES

def dump(path,obj):
    Path(path).write_text(json.dumps(obj,indent=2)+'\n')
def read(path):return json.loads(Path(path).read_text())
def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def config():return read(OUT/'protocol.json')

def initialize():
    if (OUT/'protocol.json').exists():raise RuntimeError('Protocol already exists; use a new study directory to change it.')
    cfg=dict(version='0.1.0',n=250,permutations=999,alpha=.05,
      design_draws_per_family=3,validation_draws_per_family=3,replicates=2,
      architecture_seeds={'design':2028102000,'validation':2028103000},
      population_seeds={'design':2028110000,'validation':2028120000},
      candidate_seed=2028101900,random_pairs=32,additional_measurements=2,
      family_weights={f:.25 for f in FAMILIES},quality_weights={'ideal':.5,'limited':.5},
      log_genetic_sd_range=[.025,.20],parameter_names=['a','b','k','mu','Du','Dv'],
      parameter_weights=[1/6]*6,
      objectives={'parameter_prediction':'Mean out-of-fold R2 for the six latent log-parameters, standardized within training folds; leave architecture draw group out (3 folds). Same design simulations and panel library as other objectives.',
       'expected_discovery':'Prior-weighted mean fraction of six causal markers significant.',
       'weakest_class':'Maximize the smallest quality-averaged recovery across four architecture families. Ties broken by expected discovery, then panel ID. This is a robust objective, NOT a Bayesian posterior credible bound or a guarantee for every locus.'},
      baseline=[S.NAMES[j] for j in S.BASELINE],
      scope='Known Schnakenberg mechanism and frozen assay models. Uncertain random architecture, effect sizes and quality. No likelihood/MCMC or posterior updating. Acquisition cost is represented only by equal measurement count. Validation drawn from same prior tests generalization within that prior, not mechanistic misspecification.',
      genetics='Six unlinked random markers. Independent, dense additive pleiotropy, sparse additive+dominance, mixed additive+pair interaction families. Per-parameter genetic log SD log-uniform .025-.20; independent draws per architecture. Dominance gets 25% variance in its family, interactions 50% in theirs. Remaining variance additive. Centered genotype coding; random signs and directions.',
      calibration='Each panel is a standalone procedure. 999 joint row permutations calibrate the maximum LOD across all 1000 markers AND both quality scenarios for that panel. p=(1+number null maxima >= observed LOD)/1000; p<=.05. No simultaneous correction across alternative panels, objectives or sensitivity analyses. Global-null FWER, not guaranteed strong FWER under alternatives. Target is significance at exact causal markers, not peak localization or identification of interaction terms.',
      independence='Candidate library and protocol precede design simulations. Selection lock precedes creation of validation architectures and simulations. New architecture draws AND population seeds in validation. Historical blind panel choices are admitted as explicitly identified candidates, not new discoveries.',
      uncertainty='Architecture is independent sampling unit for uncertainty; two populations per architecture are repeated samples. Small pilot: three architecture draws per family. Empirical prior-predictive recovery estimates, not posterior probabilities of biological truth.',
      null_checks=20,source_hashes={str(p.relative_to(ROOT)):digest(p) for p in [Path(__file__),Path(S.__file__),Path(F.__file__),Path(F.__file__).with_name('score.c'),Path(F.__file__).with_name('score.dylib'),Path(S.I.__file__)]})
    dump(OUT/'protocol.json',cfg)
    for sub in ['design','validation','figures','null']: (OUT/sub).mkdir(exist_ok=True)
    # Candidate pairs include historical blind choices and a uniform random
    # sample of all remaining pairs. No new genetic outcomes enter this choice.
    old=read(S.OUT/'blind_lock.json');pairs={tuple(sorted(c['indices'])):'historical biological-prediction panel' for c in old['choices'] if c['budget']==2}
    from itertools import combinations
    pool=[p for p in combinations(sorted(S.CAND),2) if p not in pairs]
    rng=np.random.default_rng(cfg['candidate_seed'])
    for j in rng.choice(len(pool),cfg['random_pairs'],replace=False):pairs[pool[j]]='uniform random pair'
    candidates=[dict(id='baseline',indices=S.BASELINE,additions=[],origin='fixed baseline')]
    for j,(pair,origin) in enumerate(sorted(pairs.items())):
        candidates.append(dict(id=f'panel_{j:02}',indices=S.BASELINE+list(pair),additions=[S.NAMES[i] for i in pair],origin=origin))
    dump(OUT/'candidates.json',candidates)
    print('LOCKED PROTOCOL AND',len(candidates)-1,'CANDIDATE PAIRS',flush=True)

def verify():
    cfg=config()
    for p,h in cfg['source_hashes'].items():assert digest(ROOT/p)==h,('Source changed',p)
    return cfg

def architecture_draws(stage):
    cfg=verify();dest=OUT/f'{stage}_architectures.json'
    if stage=='validation':
        lock=read(OUT/'selection_lock.json')
        assert lock['protocol_sha256']==digest(OUT/'protocol.json')
        assert lock['candidates_sha256']==digest(OUT/'candidates.json')
    if dest.exists():return read(dest)
    rng=np.random.default_rng(cfg['architecture_seeds'][stage]);result=[]
    for draw in range(cfg[f'{stage}_draws_per_family']):
        for family in FAMILIES:
            lo,hi=cfg['log_genetic_sd_range'];sd=np.exp(rng.uniform(np.log(lo),np.log(hi),6))
            markers=(rng.choice(10,6,replace=False)*100+rng.integers(10,90,6)).tolist()
            B=np.zeros((6,6));D=np.zeros_like(B);C=np.zeros((3,6))
            if family=='independent':B[np.arange(6),rng.permutation(6)]=rng.choice([-1.,1.],6)
            elif family=='dense_pleiotropy':B=rng.normal(size=(6,6))
            elif family=='sparse_dominance':
                B=np.diag(rng.choice([-1.,1.],6));B[np.arange(6),(np.arange(6)+1)%6]=rng.normal(size=6);D=rng.normal(size=(6,6))*(B!=0)
            else:B=rng.normal(size=(6,6));C=rng.normal(size=(3,6))
            weights={'sparse_dominance':(.75,.25,0),'mixed_interaction':(.5,0,.5)}.get(family,(1,0,0))
            for A,var,w in [(B,.5,weights[0]),(D,.25,weights[1]),(C,.25,weights[2])]:
                if w:A*=sd*np.sqrt(w)/np.sqrt(var*np.sum(A*A,axis=0))
            result.append(dict(name=f'{family}_{draw+1}',family=family,draw=draw+1,markers=markers,B=B.tolist(),D=D.tolist(),C=C.tolist(),genetic_log_sd=sd.tolist()))
    dump(dest,result);return result

def mapping(G,Y,panels,seed,permutations):
    """Joint-trait marginal LOD; per-panel genome-wide/scenario-wide calibration.
    Compiled score kernel has capacity six columns. This pilot uses <=4.
    """
    n=len(G);Q=S.T.marker_basis(G);raw=[]
    for ys in Y:
        z=ys-ys.mean(0);sd=z.std(0);sd[sd<1e-10]=1;raw.append(z/sd)
    W=np.ascontiguousarray(np.c_[*raw]);parts=[];ranks=[];coeff=[];ids=[];nc=[]
    for s in range(2):
        for p in panels:
            ix=np.array(p['indices'])+50*s;assert len(ix)<=6
            u,sing,vh=np.linalg.svd(W[:,ix],full_matrices=False);r=int(np.sum(sing>sing[0]*1e-8));assert r>=2
            c=np.zeros((6,6));c[:len(ix),:r]=vh[:r].T/sing[:r]
            pad=np.zeros(6,np.int32);pad[:len(ix)]=ix
            parts.append(u[:,:r]);ranks.append(r);coeff.append(c);ids.append(pad);nc.append(len(ix))
    coeff=np.array(coeff);ids=np.array(ids,np.int32);ranks=np.array(ranks,np.int32);nc=np.array(nc,np.int32)
    out=np.empty((1000,len(parts)));fn=F.kernel()
    def score(w):
        v=Q@w;fn(1000,100,len(parts),v,ids,coeff,ranks,nc,n,out)
        return out.reshape(1000,2,len(panels))
    lod=score(W).copy();errors=[]
    for j in sorted(set([0,len(parts)//2,len(parts)-1])):
        for m in [29,149,449,834]:
            D=np.c_[np.ones(n),G[:,m].astype(float)-1,G[:,m]==1];z=parts[j];e=z-D@np.linalg.lstsq(D,z,rcond=None)[0]
            direct=-.5*n*np.linalg.slogdet(e.T@e)[1]/np.log(10)
            errors.append(abs(direct-lod.reshape(1000,-1)[m,j]))
    assert max(errors)<1e-6,max(errors)
    null=np.empty((permutations,len(panels)));rng=np.random.default_rng(np.random.SeedSequence([seed,99]))
    for b in range(permutations):null[b]=score(W[rng.permutation(n)]).max(axis=(0,1))
    return lod,null,ranks,max(errors)

def run_one(task):
    stage,a,rep,seed=task;cfg=config();panels=read(OUT/'candidates.json');start=time.time()
    dest=OUT/stage/f'{a["name"]}_{rep}.npz'
    if dest.exists():return
    G=S.T.genome(cfg['n'],seed);latent=S.genetic_latent(G,a);P,Y,diag=S.measure(latent,seed)
    lod,null,ranks,error=mapping(G,Y,panels,seed,cfg['permutations'])
    np.savez_compressed(dest,genotypes=G,latent=latent,parameters=P,measurements=Y,lod=lod,null_maxima=null,ranks=ranks,OLS_error=error,seed=seed,diagnostics=json.dumps(diag))
    print(stage,a['name'],rep,round(time.time()-start,1),'seconds',flush=True)

def run_stage(stage):
    cfg=verify();aa=architecture_draws(stage)
    tasks=[(stage,a,r,cfg['population_seeds'][stage]+100*i+r) for i,a in enumerate(aa) for r in range(cfg['replicates'])]
    import multiprocessing as mp
    with mp.get_context('spawn').Pool(2,maxtasksperchild=1) as pool:pool.map(run_one,tasks,chunksize=1)
    extract(stage)

def extract(stage):
    cfg=config();rows=[];panels=read(OUT/'candidates.json')
    for a in read(OUT/f'{stage}_architectures.json'):
        for rep in range(cfg['replicates']):
            z=np.load(OUT/stage/f'{a["name"]}_{rep}.npz');lod=z['lod'][a['markers']];null=z['null_maxima']
            pval=(1+(null[:,None,None,:]>=lod[None]).sum(0))/(len(null)+1)
            for s,scenario in enumerate(S.SCENARIOS):
                for j,p in enumerate(panels):
                    for l,m in enumerate(a['markers']):
                        rows.append(dict(stage=stage,architecture=a['name'],family=a['family'],draw=a['draw'],replicate=rep,scenario=scenario,panel=p['id'],locus=l+1,marker=m,lod=lod[l,s,j],pvalue=pval[l,s,j],detected=pval[l,s,j]<=cfg['alpha']))
    df=pd.DataFrame(rows);df.to_csv(OUT/f'{stage}_loci.csv',index=False)
    pop=df.groupby(['architecture','family','draw','replicate','scenario','panel'],as_index=False).detected.mean().rename(columns={'detected':'recovery'})
    pop.to_csv(OUT/f'{stage}_recovery.csv',index=False)
    return df,pop

def utilities(pop,quality_weights,family_weights):
    """Reusable decision layer: weights may change without new simulations.
    Each architecture has equal weight within a family. Replicates are averaged.
    """
    assert abs(sum(quality_weights.values())-1)<1e-8 and min(quality_weights.values())>=0
    assert abs(sum(family_weights.values())-1)<1e-8 and min(family_weights.values())>=0
    x=pop.groupby(['panel','family','scenario'],as_index=False).recovery.mean()
    x['weighted']=x.recovery*x.scenario.map(quality_weights)
    classes=x.groupby(['panel','family']).weighted.sum().unstack()
    means=classes.mul(pd.Series(family_weights)).sum(axis=1)
    return pd.DataFrame({'expected_discovery':means,'weakest_class':classes.min(axis=1)}),classes

def prediction_scores():
    """Out-of-fold parameter prediction with entire architecture groups held out.
    No genotypes used as prediction features. Standardization fitted in training.
    Three draw-group folds, each contains all four families and their repeats.
    """
    cfg=config();xs=[];ys=[];fold=[]
    for a in read(OUT/'design_architectures.json'):
        for rep in range(cfg['replicates']):
            z=np.load(OUT/'design'/f'{a["name"]}_{rep}.npz');xs.append(z['latent']);ys.append(z['measurements']);fold.extend([a['draw']]*cfg['n'])
    target=np.concatenate(xs);Y=np.concatenate(ys,axis=1);fold=np.array(fold);rows=[]
    for p in read(OUT/'candidates.json'):
        for s,scenario in enumerate(S.SCENARIOS):
            raw=Y[s][:,p['indices']];sse=np.zeros(6);sst=np.zeros(6)
            for f in np.unique(fold):
                tr=fold!=f;te=~tr;x=raw[tr];v=raw[te];mu=x.mean(0);sd=x.std(0);sd[sd<1e-10]=1;x=(x-mu)/sd;v=(v-mu)/sd
                def feat(z):return np.c_[z,*[z[:,i]*z[:,j] for i in range(z.shape[1]) for j in range(i,z.shape[1])]]
                x=feat(x);v=feat(v);mu=x.mean(0);sd=x.std(0);sd[sd<1e-10]=1;x=(x-mu)/sd;v=(v-mu)/sd
                ym=target[tr].mean(0);ysd=target[tr].std(0);y=(target[tr]-ym)/ysd;test=(target[te]-ym)/ysd
                beta=np.linalg.solve(x.T@x+.01*len(x)*np.eye(x.shape[1]),x.T@y)
                sse+=np.sum((test-v@beta)**2,axis=0);sst+=np.sum(test**2,axis=0)
            r2=1-sse/sst
            rows.append(dict(panel=p['id'],scenario=scenario,parameter_prediction=float(np.dot(r2,cfg['parameter_weights'])),**dict(zip(cfg['parameter_names'],r2))))
    df=pd.DataFrame(rows);df.to_csv(OUT/'design_prediction_scores.csv',index=False)
    return df

def select():
    cfg=verify();assert not (OUT/'validation_architectures.json').exists(),'Cannot select after validation starts'
    assert not (OUT/'selection_lock.json').exists(),'Selection already locked'
    pop=pd.read_csv(OUT/'design_recovery.csv');scores,classes=utilities(pop,cfg['quality_weights'],cfg['family_weights'])
    pred=prediction_scores();pred['weighted']=pred.parameter_prediction*pred.scenario.map(cfg['quality_weights'])
    scores['parameter_prediction']=pred.groupby('panel').weighted.sum();scores.to_csv(OUT/'design_utilities.csv');classes.to_csv(OUT/'design_class_recovery.csv')
    eligible=scores.drop(index='baseline');chosen={}
    for objective in ['parameter_prediction','expected_discovery','weakest_class']:
        columns=[objective]+(['expected_discovery'] if objective!='expected_discovery' else [])
        ranked=eligible.sort_values(columns,ascending=False,kind='stable');chosen[objective]=ranked.index[0]
    dump(OUT/'selection_lock.json',dict(selections=chosen,protocol_sha256=digest(OUT/'protocol.json'),candidates_sha256=digest(OUT/'candidates.json'),design_architectures_sha256=digest(OUT/'design_architectures.json'),design_utilities_sha256=digest(OUT/'design_utilities.csv'),design_files={p.name:digest(p) for p in sorted((OUT/'design').glob('*.npz'))},created_unix=time.time()))
    print('PANELS LOCKED',chosen,flush=True)

def null_one(seed):
    cfg=config();dest=OUT/'null'/f'{seed}.npz'
    if dest.exists():return
    panels=read(OUT/'candidates.json');z=np.load(sorted((OUT/'validation').glob('*.npz'))[0]);G=S.T.genome(cfg['n'],seed)
    lod,null,ranks,error=mapping(G,z['measurements'],panels,seed,cfg['permutations'])
    np.savez_compressed(dest,observed_max=lod.max(axis=(0,1)),null_maxima=null,OLS_error=error)
    print('NULL',seed,flush=True)

def null_checks():
    verify();import multiprocessing as mp
    with mp.get_context('spawn').Pool(2) as pool:pool.map(null_one,range(2028130000,2028130000+config()['null_checks']))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['initialize','design','select','validation','null']);args=parser.parse_args()
    if args.stage in ['design','validation']:run_stage(args.stage)
    else:{'initialize':initialize,'select':select,'null':null_checks}[args.stage]()
