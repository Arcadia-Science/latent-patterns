from pathlib import Path
import ctypes,time,json
import numpy as np
from .common import marker_basis, compile_kernel

_FN=None

def basis(Y,parents,children):
 n=len(Y);W=Y-Y.mean(0);sd=W.std(0);W[:,sd<1e-10]=0;sd[sd<1e-10]=1;W/=sd
 U,s,v=np.linalg.svd(W,full_matrices=False);r=int(np.sum(s>s[0]*1e-8));assert r<n-3,'Insufficient residual degrees of freedom.'
 U=np.ascontiguousarray(U[:,:r]);Z=s[:r,None]*v[:r];coeff=[];offset=[];rank=[];col=0;errors=[]
 def orth(ix):
  if not ix:return np.empty((r,0))
  u,d,_=np.linalg.svd(Z[:,ix],full_matrices=False)
  keep=0 if d[0]<1e-10 else int(np.sum(d>d[0]*1e-8))
  direct=np.linalg.svd(W[:,ix],compute_uv=False)
  rd=0 if direct[0]<1e-10 else int(np.sum(direct>direct[0]*1e-8))
  assert keep==rd,(ix,keep,rd)
  return u[:,:keep]
 for ix in parents:
  b=orth(ix);offset.append(col);rank.append(b.shape[1]);coeff.append(b);col+=b.shape[1]
  if b.shape[1]:errors.append(float(np.max(abs(b.T@b-np.eye(b.shape[1])))))
 lost=[];cr=[];ci=[]
 for p,j in children:
  ix=[x for x in parents[p] if x!=j];sub=orth(ix);cr.append(sub.shape[1]);ci.append(p)
  assert rank[p]-sub.shape[1] in [0,1]
  if sub.shape[1]==rank[p]:lost.append(-1);continue
  w=Z[:,j].copy()
  for _ in range(2):w-=sub@(sub.T@w)
  norm=np.linalg.norm(w);assert norm>1e-8;w/=norm
  errors.append(float(np.max(abs(sub.T@w))) if sub.shape[1] else 0.)
  coeff.append(w[:,None]);lost.append(col);col+=1
 return U,np.ascontiguousarray(np.concatenate(coeff,axis=1)),*[np.array(x,np.int32) for x in [offset,rank,ci,lost,cr]],dict(full_rank=r,all_SVD_ranks_agree=True,max_orthogonality_error=max(errors))

def kernel():
 global _FN
 if _FN is None:
  lib=ctypes.CDLL(str(compile_kernel('pair_score')));f=lib.score;ptr=np.ctypeslib.ndpointer
  f.argtypes=[ctypes.c_int]*5+[ptr(np.float64)]+[ptr(np.int32)]*5+[ctypes.c_int,ptr(np.float64),ptr(np.float64)];f.restype=None;_FN=f
 return _FN

def reference(G,Y,panels,lod):
 n,m=G.shape;err=0.
 for j in sorted(set([0,min(19,len(panels)-1),len(panels)//3,len(panels)//2,len(panels)-1])):
  x=Y[:,panels[j]];x=x-x.mean(0);sd=x.std(0);x[:,sd<1e-10]=0;sd[sd<1e-10]=1;x/=sd
  u,s,_=np.linalg.svd(x,full_matrices=False);r=0 if s[0]<1e-10 else int(np.sum(s>s[0]*1e-8));u=u[:,:r]
  for marker in [0,37,128,272,422,686,764,m-1]:
   if marker>=m:continue
   D=np.c_[np.ones(n),G[:,marker].astype(float)-1,G[:,marker]==1];e=u-D@np.linalg.lstsq(D,u,rcond=None)[0]
   val=0. if r==0 else -.5*n*np.linalg.slogdet(e.T@e)[1]/np.log(10)
   err=max(err,abs(val-lod[marker,j]))
 assert err<1e-6,err
 return err

def mapping(G,Y,parents,children,seed,perms,label):
 n,m=G.shape;start=time.time()
 U,C,offset,rank,ci,lost,cr,checks=basis(Y,parents,children)
 Q=marker_basis(G);assert np.isfinite(Q).all()
 nparents=len(parents);total=nparents+len(children);projection=np.empty((2*m,C.shape[1]));scan=np.empty((m,total));maxima=np.empty(total);fn=kernel()
 allpanels=parents+[[j for j in parents[p] if j!=removed] for p,removed in children]
 def score(order,keep):
  np.matmul(Q@U[order],C,out=projection)
  fn(m,C.shape[1],n,nparents,len(children),projection,offset,rank,ci,lost,cr,int(keep),scan,maxima)
  return maxima
 score(np.arange(n),True);lod=scan.copy();checks['direct_LOD_error']=reference(G,Y,allpanels,lod)
 rng=np.random.default_rng(seed);null=np.empty((perms,total))
 for b in range(perms):
  perm=rng.permutation(n);null[b]=score(perm,b==0)
  if b==0:checks['permuted_direct_LOD_error']=reference(G,Y[perm],allpanels,scan)
  if b==0 or (b+1)%100==0:print(label,'permutations',b+1,'/',perms,'seconds',round(time.time()-start,1),flush=True)
 checks.update(seconds=time.time()-start,parents=nparents,deletions=len(children),projection_columns=C.shape[1])
 return lod,null,np.r_[rank,cr],checks
