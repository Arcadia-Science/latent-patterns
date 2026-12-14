"""Measurement selection under imperfect knowledge: lock design, then validate.

Ground-truth developments and all 50 true observers remain frozen. Misspecification
affects design simulations and their predicted rankings, never the test organisms.
"""
import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
from pathlib import Path
import sys,json,time,ctypes,subprocess,hashlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[3];OUT=ROOT/'outputs/imperfect-knowledge'
OLD=ROOT/'outputs/assay-transfer'
sys.path.insert(0,str(OLD/'code'))
import run as T
from measurement_benchmark import DENSE_TIMES,observe
from assumed_panel import extended as assumed_extended
ARCHS=T.ARCHS;SCENARIOS=T.SCENARIOS;NAMES=T.NAMES;CANDIDATES=T.CANDIDATES
BASELINE=T.BASELINE;SEED=2028100900;N=128
MODELS=['correct','diffusion_ratio_low','diffusion_ratio_high','saturation_mild','saturation_strong','simple_genetics']
ENSEMBLE=['diffusion_ratio_low','diffusion_ratio_high','saturation_mild','saturation_strong']
VALIDATION_SEEDS=list(range(2028101201,2028101221))

def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def initialize():
    protocol=OUT/'protocol.json'
    if protocol.exists():return
    dependencies=[OLD/'code/run.py',OLD/'design_lock.json',*sorted((OLD/'design').glob('*.npz')),*(T.SOURCE/x for x in ['panel.py','measurement_benchmark.py','simulate_population.py','rd_solver.c']),Path(__file__),Path(__file__).with_name('assumed_solver.c'),Path(__file__).with_name('assumed_panel.py')]
    hashes={str(p.relative_to(ROOT)):digest(p) for p in dependencies}
    previous=json.loads((OLD/'design_lock.json').read_text())
    for p,h in previous['hashes'].items():assert digest(ROOT/p)==h
    protocol.write_text(json.dumps(dict(
        design_seed=SEED,design_n=N,design_source='Previously frozen 128 design backgrounds and correct-model counterfactual means; no previous validation outcomes enter any selection score.',
        architectures=ARCHS,validation_seeds=VALIDATION_SEEDS,validation_n=250,primary_mapping_n=125,secondary_mapping_n=250,
        baseline=[NAMES[i] for i in BASELINE],candidate_measurements=[NAMES[i] for i in CANDIDATES],hashes=hashes,
        hypotheses={
          'correct':'Same oracle-informed model and design procedure as the prior study.',
          'diffusion_ratio_low':'Assumed Du multiplied by 1.25 and Dv divided by 1.25. Dv/Du is 0.64 times truth; genetic log effects unchanged.',
          'diffusion_ratio_high':'Assumed Du divided by 1.25 and Dv multiplied by 1.25. Dv/Du is 1.5625 times truth; genetic log effects unchanged.',
          'saturation_mild':'Assume rate k U^2 V (1+1/K)/(1+U/K), K=10; normalized to the true rate at U=1. Equilibrium initialization and activity reporter use this same assumed law.',
          'saturation_strong':'Same saturating assumed rate with K=2. This changes feedback and pattern formation, not just numerical noise.',
          'simple_genetics':'For the interaction architecture, replace pure Du epistasis by two additive effects .35/sqrt(2), preserving theoretical log-Du variance. For the compensated architecture, omit b+k pleiotropy and restore b-only effect .08, preserving marginal variance. Reference/polygenic are unchanged controls. Other loci and genetic directions remain known.',
          'assay_optimistic':'Correct-model ideal-assay rankings used even when the true extension assays are limited. No new simulations or outcome-based tuning.',
          'uncertainty_ensemble':'Equal average percentile ranks across the four mechanistically wrong diffusion/saturation models, excluding correct and simple_genetics. Select maximum average rank, deterministic panel-order tie break.'},
        selection='Unchanged counterfactual genotype-mean innovation score from assay-transfer. Target-specific additions; not a universal three-measurement panel. Each scenario uses its own assumed observation model except assay_optimistic.',
        analysis='Both sample sizes are scanned separately with 999 shared permutations and genome x 49 candidate panels x 2 true assay scenarios maxima. Primary comparisons at n=125; n=250 is secondary, not a combined significance family. Primary outcomes are paired recovery differences versus correct-model selection and random non-control addition, and median paired LOD loss versus correct selection. Equal architecture weighting for pooled summaries; resample the 20 population seeds as clusters.',
        calibration='Reuses the verified frozen joint-trait mapping implementation. Direct-regression checks in every scan; fresh independent-genome global-null audit at primary n=125. Known-pair interaction test is not repeated in this experiment.',
        interpretation='Tests chosen misspecifications within one reaction-diffusion family. True target directions/locus positions still inform design. No unknown-locus discovery, fitted biological model, acquisition-cost optimization, or real-organism validation is claimed. Original37 stay unchanged in ideal/limited; those labels alter only the 13 extensions.'
    ),indent=2))

def verify_protocol():
    p=json.loads((OUT/'protocol.json').read_text())
    for path,h in p['hashes'].items():assert digest(ROOT/path)==h,(path,'changed')
    return p

def build_assumed_solver():
    source=Path(__file__).with_name('assumed_solver.c');libpath=OUT/'code/assumed_solver.dylib'
    if not libpath.exists():subprocess.run(['cc','-O3','-std=c99','-shared','-fPIC',str(source),'-o',str(libpath),'-lm'],check=True)
    lib=ctypes.CDLL(str(libpath));fn=lib.simulate;ptr=np.ctypeslib.ndpointer
    fn.argtypes=[ctypes.c_int,ptr(np.int32,flags='C_CONTIGUOUS'),ptr(np.float64,flags='C_CONTIGUOUS'),ptr(np.float64,flags='C_CONTIGUOUS'),ctypes.c_int,ptr(np.float64,flags='C_CONTIGUOUS'),ctypes.c_double,ptr(np.float64,flags='C_CONTIGUOUS')]
    fn.restype=ctypes.c_int
    return fn

def assumed_parameters(G,seed,arch,model):
    P,E=T.architecture(G,seed)[arch];P=P.copy();E=E.copy()
    if model=='diffusion_ratio_low':P[:,4]*=1.25;P[:,5]/=1.25
    if model=='diffusion_ratio_high':P[:,4]/=1.25;P[:,5]*=1.25
    if model=='simple_genetics':
        if arch=='interaction':
            base,_=T.architecture(G,seed)['reference']
            logdu=np.log(base[:,4])-.35*(G[:,449]-1)+.35/np.sqrt(2)*(G[:,449]+G[:,149]-2)
            P[:,4]=np.exp(logdu)
        elif arch=='compensated':P,E=T.architecture(G,seed)['reference']
    return P,E

def simulated_measurements(P,E,seed,K,step=1.):
    """Equivalent to frozen phenotypes for K=0, but reaction law can saturate."""
    fn=build_assumed_solver();n=len(P);mask=T.MASK;nc=T.NC
    F=np.full((n,4,2,40,40),np.nan,np.float32);H=np.empty((n,len(DENSE_TIMES)))
    def develop_one(i):
        p=np.r_[P[i],K].astype(float);u=(p[0]+p[1])/p[3]
        v=p[1]/(p[2]*u*u)
        if K>0:v*=(1+u/K)/(1+1/K)
        rng=np.random.default_rng(np.random.SeedSequence([seed,2,i,0]))
        init=np.array([u,v])[:,None]*(1+rng.uniform(-.02,.02,(2,nc)))
        arr=np.empty((len(DENSE_TIMES),2,nc))
        status=fn(nc,T.NBR,p,init,len(DENSE_TIMES),DENSE_TIMES,step,arr)
        # A diffusion-stable step can still violate positivity for fast reaction
        # kinetics. Retry the same organism from its original initial state;
        # never clip concentrations or discard a biological parameter draw.
        retry=0
        while status!=0 and retry<4:
            retry+=1
            status=fn(nc,T.NBR,p,init,len(DENSE_TIMES),DENSE_TIMES,step/(2**retry),arr)
        if retry:print('NUMERICAL_RETRY',i,K,retry,status,flush=True)
        assert status==0,(i,status,K)
        # Match frozen float32 saved fields and CV history conversion exactly.
        arr=arr.astype(np.float32);u=arr[:,0].astype(float)
        return i,arr[[0,4,23,24]],u.std(1)/u.mean(1)
    with ThreadPoolExecutor(max_workers=3) as pool:
        for i,f,h in pool.map(develop_one,range(n)):F[i][:,:,mask]=f;H[i]=h
    B,checks=observe(F,mask,E,H,seed,True)
    initial=np.ascontiguousarray(F[:,-1][:,:,mask],dtype=float);delta=.05*initial[:,1].mean(1)
    A=np.empty((n,2,len(T.TIMES),2,nc))
    def branch(i):
        p=np.r_[P[i],K].astype(float);out=np.empty((2,len(T.TIMES),2,nc))
        for b in [0,1]:
            state=initial[i].copy();state[1]+=b*delta[i]
            assert fn(nc,T.NBR,p,state,len(T.TIMES),T.TIMES,.05*step,out[b])==0
        return i,out
    with ThreadPoolExecutor(max_workers=3) as pool:
        for i,a in pool.map(branch,range(n)):A[i]=a
    ext=assumed_extended(A,P,mask,np.random.SeedSequence([seed,70]),np.random.SeedSequence([seed,71]),saturation=K)
    Y=np.stack([np.c_[B,ext[s]] for s in SCENARIOS])
    assert np.isfinite(Y).all()
    diagnostic=dict(mean_U_CV=float(B[:,NAMES.index('u_cv')].mean()),fraction_patterned=float(np.mean(B[:,NAMES.index('u_cv')]>.05)),mean_U=float(B[:,2].mean()),mean_V=float(B[:,3].mean()))
    return Y,diagnostic

def design_one(task):
    arch,model=task;start=time.time();G=T.genome(N,SEED);path=OUT/'design'/f'{arch}_{model}.npz'
    if path.exists():return str(path)
    if model=='correct' or (model=='simple_genetics' and arch in ['reference','polygenic']):
        Y=np.load(OLD/'design'/f'{arch}_baseline.npz')['measurements']
        means=np.stack([np.load(OLD/'design'/f"{arch}_{q['target']}_counterfactual.npz")['means'] for q in T.targets(arch)])
        diag=dict(mean_U_CV=float(Y[0,:,4].mean()),fraction_patterned=float(np.mean(Y[0,:,4]>.05)),mean_U=float(Y[0,:,2].mean()),mean_V=float(Y[0,:,3].mean()))
    else:
        K={'saturation_mild':10.,'saturation_strong':2.}.get(model,0.)
        P,E=assumed_parameters(G,SEED,arch,model)
        Y,diag=simulated_measurements(P,E,SEED,K)
        means=[]
        for q in T.targets(arch):
            cells=[]
            for d in [0,1,2]:
                gc=G.copy();gc[:,q['marker']]=d
                pc,ec=assumed_parameters(gc,SEED,arch,model)
                yc,_=simulated_measurements(pc,ec,SEED,K);cells.append(yc.mean(1))
            means.append(np.stack(cells,axis=1))
            print('DESIGN',arch,model,q['target'],round(time.time()-start,1),flush=True)
        means=np.stack(means)
    scores=np.stack([[T.prediction(Y[s],m[s]) for s in range(2)] for m in means])
    np.savez_compressed(path,measurements=Y,counterfactual_means=means,scores=scores,diagnostics=json.dumps(diag))
    return str(path)

def design():
    initialize();verify_protocol()
    if (OUT/'design_lock.json').exists():raise RuntimeError('Already locked.')
    build_assumed_solver()
    import multiprocessing as mp
    tasks=[(a,m) for m in MODELS for a in ARCHS]
    with mp.get_context('spawn').Pool(2,maxtasksperchild=1) as pool:pool.map(design_one,tasks,chunksize=1)
    rows=[];chosen=[];diagnostics=[]
    for arch in ARCHS:
        arrays={m:np.load(OUT/'design'/f'{arch}_{m}.npz')['scores'] for m in MODELS}
        for m in MODELS:
            diag=json.loads(str(np.load(OUT/'design'/f'{arch}_{m}.npz')['diagnostics']))
            diagnostics.append(dict(architecture=arch,model=m,**diag))
        arrays['assay_optimistic']=np.repeat(arrays['correct'][:,0:1,:],2,axis=1)
        ranks=np.stack([np.apply_along_axis(lambda v:pd.Series(v).rank(method='average',pct=True).to_numpy(),2,arrays[m]) for m in ENSEMBLE])
        arrays['uncertainty_ensemble']=ranks.mean(0)
        for model,scores in arrays.items():
            for j,q in enumerate(T.targets(arch)):
                for s,scenario in enumerate(SCENARIOS):
                    best=int(np.argmax(scores[j,s]))
                    chosen.append(dict(architecture=arch,model=model,scenario=scenario,**q,candidate=NAMES[CANDIDATES[best]],score=float(scores[j,s,best])))
                    for c,score in enumerate(scores[j,s]):rows.append(dict(architecture=arch,model=model,scenario=scenario,**q,candidate=NAMES[CANDIDATES[c]],score=score))
    pd.DataFrame(rows).to_csv(OUT/'predictions.csv',index=False);pd.DataFrame(chosen).to_csv(OUT/'selections.csv',index=False)
    pd.DataFrame(diagnostics).to_csv(OUT/'design_diagnostics.csv',index=False)
    lock=dict(protocol_sha256=digest(OUT/'protocol.json'),selections=chosen,predictions_sha256=digest(OUT/'predictions.csv'),selections_sha256=digest(OUT/'selections.csv'),validation_seeds=VALIDATION_SEEDS)
    (OUT/'design_lock.json').write_text(json.dumps(lock,indent=2))
    print('LOCKED',len(chosen),'choices',flush=True)

def validate_one(task):
    arch,rep,seed=task;start=time.time();dest=OUT/'populations'/f'{arch}_{rep:02}.npz'
    if not dest.exists():
        G=T.genome(250,seed);P,E=T.architecture(G,seed)[arch];Y,checks=T.phenotypes(P,E,seed)
        np.savez_compressed(dest,genotypes=G,parameters=P,measurements=Y,seed=seed)
    z=np.load(dest);G=z['genotypes'];Y=z['measurements']
    for n in [125,250]:
        scan=OUT/'populations'/f'{arch}_{rep:02}_mapping_n{n}.npz'
        if scan.exists():continue
        # The first 125 rows are an IID subset; row order is generated, not sorted.
        lod,null,usable,error=T.mapping(G[:n],Y[:,:n],seed)
        np.savez_compressed(scan,lod=lod,null_maxima=null,usable=usable,OLS_error=error)
    print('VALIDATED',arch,rep,round(time.time()-start,1),flush=True)

def validate():
    verify_protocol();lock=json.loads((OUT/'design_lock.json').read_text())
    assert lock['protocol_sha256']==digest(OUT/'protocol.json')
    assert lock['predictions_sha256']==digest(OUT/'predictions.csv')
    assert lock['selections_sha256']==digest(OUT/'selections.csv')
    import multiprocessing as mp
    tasks=[(a,rep,seed) for rep,seed in enumerate(VALIDATION_SEEDS,1) for a in ARCHS]
    with mp.get_context('spawn').Pool(2,maxtasksperchild=1) as pool:pool.map(validate_one,tasks,chunksize=1)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['initialize','design','validate']);args=p.parse_args();globals()[args.stage]()
