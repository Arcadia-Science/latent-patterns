from pathlib import Path
import ctypes,time,json
import numpy as np
from .common import marker_basis, compile_kernel

_FN=None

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

def kernel():
    global _FN
    if _FN is None:
        lib=ctypes.CDLL(str(compile_kernel('nested_score')))
        fn=lib.nested_score;ptr=np.ctypeslib.ndpointer
        fn.argtypes=[ctypes.c_int]*5+[ptr(np.float64),ptr(np.int32),ptr(np.int32),ctypes.c_int,ptr(np.float64),ptr(np.float64)]
        fn.restype=None;_FN=fn
    return _FN

def mapping(G,Y,orders,sizes,permutations,seed,out):
    n,m=G.shape;c=len(orders);ks=len(sizes);start=time.time()
    U,C,offsets,ranks,checks=build_bases(Y,orders,sizes)
    Q=marker_basis(G);assert np.isfinite(Q).all(),'Marker with no genotype variation.'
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
