"""Numerically equivalent compiled acceleration of the frozen mapping test.
Only small per-panel whitening products move to C; calibration, permutations,
rank tolerance and regression checks remain the frozen study implementation.
"""
import ctypes
from pathlib import Path
import numpy as np
import study as S
_FN=None
def kernel():
 global _FN
 if _FN is None:
  lib=ctypes.CDLL(str(Path(__file__).with_name('score.dylib')));fn=lib.scores;ptr=np.ctypeslib.ndpointer
  fn.argtypes=[ctypes.c_int]*3+[ptr(np.float64),ptr(np.int32),ptr(np.float64),ptr(np.int32),ptr(np.int32),ctypes.c_int,ptr(np.float64)];fn.restype=None;_FN=fn
 return _FN

def mapping(G,Y,spec,seed):
 n=len(G);Q=S.T.marker_basis(G);parts=[];ranks=[];coefficients=[];column_ids=[]
 raw=[]
 for ys in Y:
  z=ys-ys.mean(0);sd=z.std(0);sd[sd<1e-10]=1;raw.append(z/sd)
 W=np.ascontiguousarray(np.c_[*raw])
 for q in spec:
  ids=np.array(q['indices'])+50*S.SCENARIOS.index(q['scenario']);x=W[:,ids]
  u,s,vh=np.linalg.svd(x,full_matrices=False);rank=int(np.sum(s>s[0]*1e-8));assert rank>=2
  parts.append(u[:,:rank]);ranks.append(rank)
  coef=np.zeros((6,6));coef[:len(ids),:rank]=vh[:rank].T/s[:rank];coefficients.append(coef)
  padded=np.zeros(6,dtype=int);padded[:len(ids)]=ids;column_ids.append(padded)
 coefficients=np.array(coefficients);column_ids=np.array(column_ids,np.int32)
 rank_array=np.array(ranks,np.int32);ncols=np.array([len(q['indices']) for q in spec],np.int32);out=np.empty((1000,len(spec)));fn=kernel()
 def score(w):
  v=Q@w
  fn(1000,W.shape[1],len(spec),v,column_ids,coefficients,rank_array,ncols,n,out)
  return out
 lod=score(W).copy();errors=[]
 for j in [0,1,3,27,39,40,79]:
  for marker in [29,149,449,834]:
   D=np.c_[np.ones(n),G[:,marker]-1,G[:,marker]==1];z=parts[j];r=z-D@np.linalg.lstsq(D,z,rcond=None)[0];direct=-.5*n*np.linalg.slogdet(r.T@r)[1]/np.log(10);errors.append(abs(direct-lod[marker,j]))
 assert max(errors)<1e-6,max(errors)
 null=np.empty((S.PERMS,4));rng=np.random.default_rng(np.random.SeedSequence([seed,99]));groups=[np.array([i for i,q in enumerate(spec) if q['budget']==b]) for b in S.BUDGETS]
 for k in range(S.PERMS):
  v=score(W[rng.permutation(n)])
  null[k]=[v[:,ix].max() for ix in groups]
 return lod,null,np.array(ranks),max(errors)

