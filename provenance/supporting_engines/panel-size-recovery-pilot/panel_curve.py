"""Nested random-panel recovery curves on a saved population.

No developmental simulation is necessary. The only required data are genotype
and measurement arrays, causal-marker ground truth, and measurement names.
Random measurement orderings and genotype permutations are separate operations.
The supplied main() adapter reads our saved patternqtl experiment files.
"""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
from pathlib import Path
import argparse,ctypes,hashlib,json,time,sys
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'outputs/architecture-blind-selection/code'))
import study as S

def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def dump(path,obj):Path(path).write_text(json.dumps(obj,indent=2)+'\n')
def read(path):return json.loads(Path(path).read_text())

def build_bases(Y,orders,sizes):
    """Factor all phenotype panels through one full-data orthonormal basis.

    Modified Gram-Schmidt with two reorthogonalization passes makes each random
    ordering nested. Only constant/numerically dependent directions are omitted.
    Every requested panel's rank is independently checked against direct SVD.
    Using Q @ U[permutation] once per permutation shares work across all panels;
    this is algebraic reuse, not an approximation to the mapping test.
    """
    n,p=Y.shape
    assert np.isfinite(Y).all(),'Nonfinite measurements require an explicit missing-data policy.'
    W=Y-Y.mean(0);sd=W.std(0);constant=sd<1e-10
    W[:,constant]=0;sd[constant]=1;W/=sd
    u,s,vh=np.linalg.svd(W,full_matrices=False)
    fullrank=int(np.sum(s>s[0]*1e-8));U=np.ascontiguousarray(u[:,:fullrank]);Z=s[:fullrank,None]*vh[:fullrank]
    coeff=[];ranks=[];offsets=[];offset=0;maxorth=0.;mismatches=[]
    for chain,order in enumerate(orders):
        basis=[];prefix=[0]
        for j in order:
            v=Z[:,j].copy()
            if basis:
                b=np.column_stack(basis)
                for _ in range(2):v-=b@(b.T@v)
            norm=np.linalg.norm(v)
            if norm>1e-8*np.sqrt(n):basis.append(v/norm)
            prefix.append(len(basis))
        b=np.column_stack(basis);assert b.shape[1]==fullrank
        maxorth=max(maxorth,float(np.max(abs(b.T@b-np.eye(fullrank)))))
        offsets.append(offset);offset+=len(basis);coeff.append(b);ranks.append([prefix[k] for k in sizes])
        for k in sizes:
            vals=np.linalg.svd(W[:,order[:k]],compute_uv=False)
            reference=0 if vals[0]<1e-10 else int(np.sum(vals>vals[0]*1e-8))
            if reference!=prefix[k]:mismatches.append([chain,k,reference,prefix[k]])
    assert not mismatches,('Ambiguous numerical ranks; choose a documented tolerance before analysis.',mismatches[:5])
    return U,np.ascontiguousarray(np.concatenate(coeff,axis=1)),np.array(offsets,np.int32),np.array(ranks,np.int32),dict(full_rank=fullrank,constant_columns=np.where(constant)[0].tolist(),max_basis_orthogonality_error=maxorth,all_panel_SVD_ranks_agree=True)

_FN=None
def kernel():
    global _FN
    if _FN is None:
        lib=ctypes.CDLL(str(Path(__file__).with_name('nested_score.dylib')))
        fn=lib.nested_score;ptr=np.ctypeslib.ndpointer
        fn.argtypes=[ctypes.c_int]*5+[ptr(np.float64),ptr(np.int32),ptr(np.int32),ctypes.c_int,ptr(np.float64),ptr(np.float64)]
        fn.restype=None;_FN=fn
    return _FN

def mapping(G,Y,orders,sizes,permutations,seed,out):
    n,m=G.shape;c=len(orders);ks=len(sizes);start=time.time()
    U,C,offsets,ranks,checks=build_bases(Y,orders,sizes)
    Q=S.T.marker_basis(G);assert np.isfinite(Q).all(),'Marker with no genotype variation.'
    projection=np.empty((2*m,C.shape[1]));scan=np.empty((m,c*ks));maxima=np.empty(c*ks);fn=kernel()
    def score(order,keep=False):
        np.matmul(Q@U[order],C,out=projection)
        fn(m,c,ks,C.shape[1],n,projection,offsets,ranks,int(keep),scan,maxima)
        return maxima
    score(np.arange(n),True);observed=scan.copy().reshape(m,c,ks)
    checks['direct_regression_max_error']=direct_check(G,Y,orders,sizes,observed)
    null=np.empty((permutations,c,ks));rng=np.random.default_rng(seed)
    startperm=time.time()
    for b in range(permutations):
        order=rng.permutation(n);null[b]=score(order).reshape(c,ks)
        if b==0:
            score(order,True)
            checks['first_permutation_direct_regression_max_error']=direct_check(G,Y[order],orders,sizes,scan.reshape(m,c,ks))
        if (b+1)%50==0 or b==0:
            np.savez_compressed(out/'progress.npz',completed=b+1,elapsed=time.time()-startperm)
            print('PERMUTATIONS',b+1,'/',permutations,'elapsed',round(time.time()-startperm,1),flush=True)
    checks['seconds']=time.time()-start;checks['mapping_seconds']=time.time()-startperm
    # All-50 panels are identical, even though each ordering gives a different
    # orthonormal basis. This is a useful full-width implementation check.
    if Y.shape[1] in sizes:
        j=sizes.index(Y.shape[1]);err=float(np.max(abs(observed[:,:,j]-observed[:,0,j,None])))
        checks['full_panel_order_invariance_LOD_error']=err;assert err<1e-7,err
        nullerr=float(np.max(abs(null[:,:,j]-null[:,0,j,None])))
        checks['full_panel_order_invariance_null_error']=nullerr;assert nullerr<1e-7,nullerr
    return observed,null,ranks,checks

def direct_check(G,Y,orders,sizes,lod):
    """Independent direct joint regression at sampled markers and panel sizes."""
    n,m=G.shape;errors=[]
    chains=sorted(set([0,len(orders)//2,len(orders)-1]))
    columns=sorted(set([0,min(1,len(sizes)-1),len(sizes)//2,len(sizes)-1]))
    for c in chains:
        for k in columns:
            x=Y[:,orders[c,:sizes[k]]];x=x-x.mean(0);sd=x.std(0);x[:,sd<1e-10]=0;sd[sd<1e-10]=1;x/=sd
            u,s,_=np.linalg.svd(x,full_matrices=False);rank=0 if s[0]<1e-10 else int(np.sum(s>s[0]*1e-8));z=u[:,:rank]
            for marker in [0,m//3,m//2,m-1]:
                D=np.c_[np.ones(n),G[:,marker].astype(float)-1,G[:,marker]==1]
                e=z-D@np.linalg.lstsq(D,z,rcond=None)[0]
                value=0. if rank==0 else -.5*n*np.linalg.slogdet(e.T@e)[1]/np.log(10)
                errors.append(abs(value-lod[marker,c,k]))
    err=float(max(errors));assert err<1e-6,err
    return err

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--population',type=Path,default=ROOT/'outputs/bayesian-panel-design-v1/validation/independent_1_0.npz')
    p.add_argument('--architectures',type=Path,default=ROOT/'outputs/bayesian-panel-design-v1/validation_architectures.json')
    p.add_argument('--architecture',default='independent_1')
    p.add_argument('--scenario',choices=S.SCENARIOS,default='limited')
    p.add_argument('--output',type=Path,default=Path(__file__).resolve().parents[1])
    p.add_argument('--orderings',type=int,default=200)
    p.add_argument('--permutations',type=int,default=999)
    p.add_argument('--sizes',type=int,nargs='+',default=list(range(1,11))+list(range(15,51,5)))
    p.add_argument('--ordering-seed',type=int,default=2028150000)
    p.add_argument('--permutation-seed',type=int,default=2028150001)
    a=p.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=True)
    assert a.orderings>0 and a.permutations>=19
    assert a.sizes==sorted(set(a.sizes)) and min(a.sizes)>=1 and max(a.sizes)<=50
    z=np.load(a.population);G=z['genotypes'];Y=z['measurements'][S.SCENARIOS.index(a.scenario)]
    assert Y.shape==(len(G),50)
    arch=next(x for x in read(a.architectures) if x['name']==a.architecture)
    rng=np.random.default_rng(a.ordering_seed);orders=np.stack([rng.permutation(50) for _ in range(a.orderings)])
    protocol=dict(population=str(a.population.resolve()),population_sha256=digest(a.population),architecture_source=str(a.architectures.resolve()),architecture_source_sha256=digest(a.architectures),architecture=arch,scenario=a.scenario,n=len(G),markers=G.shape[1],names=S.NAMES,panel_sizes=a.sizes,orderings=a.orderings,permutations=a.permutations,ordering_seed=a.ordering_seed,permutation_seed=a.permutation_seed,alpha=.05,
      question='Conditional on one fixed population, how does calibrated causal-marker recovery vary across uniformly random nested measurement panels?',
      pool='All frozen 50 definitions, including the five explicit control/redundancy traits. No mandatory baseline. Requested endpoint of 50 requires this full-pool definition. Size counts assay definitions, not independent dimensions or acquisition costs.',
      sampling='Each ordering is independent and uniform. Its prefix at each size is a uniform subset. Panels within an ordering are nested; repeats of the same subset across orderings are retained. At size50 every ordering yields exactly the same panel.',
      calibration='Per-panel maximum marginal additive+dominance Wilks LOD across all markers; 999 shared genotype-row permutations by default. p=(1+null maxima >= causal-marker LOD)/(B+1), alpha=.05. One scenario only. Separate discovery procedures, not simultaneous inference across panels/sizes. Recovery at exact causal markers, not peak localization.',
      uncertainty='Bands describe random-panel spread and Monte Carlo uncertainty over sampled orderings, conditional on this one fixed population and permutation bank. No biological population, architecture or full calibration uncertainty is estimated.',
      numerical='Full standardized field SVD followed by twice-reorthogonalized nested QR. Every requested panel rank checked against direct SVD. Rank-zero panels have LOD0 and p1. No ridge in mapping; duplicated/constant directions omitted. Refuse ranks inconsistent with direct SVD.',
      source_hashes={str(f.resolve()):digest(f) for f in [Path(__file__),Path(__file__).with_name('nested_score.c'),Path(__file__).with_name('nested_score.dylib')]})
    if (out/'protocol.json').exists():assert read(out/'protocol.json')==protocol,'Use a new output directory to change a frozen run.'
    else:
        dump(out/'protocol.json',protocol);np.save(out/'orderings.npy',orders)
        pd.DataFrame(orders+1,columns=[f'position_{i+1}' for i in range(50)]).to_csv(out/'orderings_1based.csv',index=False)
    if (out/'mapping.npz').exists():print('Mapping already complete; use summarize.py for figures.');return
    print('LOCKED',len(G),'organisms;',len(orders),'orderings;',len(a.sizes),'sizes;',a.scenario,flush=True)
    lod,null,ranks,checks=mapping(G,Y,orders,a.sizes,a.permutations,a.permutation_seed,out)
    np.savez_compressed(out/'mapping.npz',lod=lod,null_maxima=null,ranks=ranks)
    dump(out/'checks.json',checks);print('DONE',checks,flush=True)
if __name__=='__main__':main()
