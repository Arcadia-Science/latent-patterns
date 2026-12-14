"""Standalone assay, pair complementarity, and matched deletion experiment.
Shared exact linear algebra; panel-specific genome-wide permutation calibration.
This experiment is exploratory on one saved population, not independent validation.
"""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import argparse,ctypes,hashlib,json,sys,time,itertools
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'outputs/panel-size-recovery-pilot/code'))
import panel_curve as P

def read(p):return json.loads(Path(p).read_text())
def dump(p,x):Path(p).write_text(json.dumps(x,indent=2)+'\n')
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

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

_FN=None
def kernel():
 global _FN
 if _FN is None:
  lib=ctypes.CDLL(str(Path(__file__).with_name('score.dylib')));f=lib.score;ptr=np.ctypeslib.ndpointer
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
 Q=P.S.T.marker_basis(G);assert np.isfinite(Q).all()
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

def main():
 parser=argparse.ArgumentParser();parser.add_argument('--source',type=Path,default=ROOT/'outputs/panel-size-recovery-pilot');parser.add_argument('--output',type=Path,default=Path(__file__).resolve().parents[1]);a=parser.parse_args();out=a.output.resolve();out.mkdir(exist_ok=True,parents=True)
 src=a.source.resolve();old=read(src/'protocol.json');z=np.load(old['population']);G=z['genotypes'];Y=z['measurements'][P.S.SCENARIOS.index(old['scenario'])];orders=np.load(src/'orderings.npy')
 assert digest(old['population'])==old['population_sha256']
 sizes=[5,10,20];assert all(k in old['panel_sizes'] for k in sizes+[50])
 parents=[];meta=[]
 for c,order in enumerate(orders):
  for k in sizes:
   parents.append(sorted(order[:k].tolist()));meta.append(dict(ordering=c+1,size=k,source_size_index=old['panel_sizes'].index(k)))
 parents.append(list(range(50)));meta.append(dict(ordering=1,size=50,source_size_index=old['panel_sizes'].index(50)))
 children=[(p,j) for p,ix in enumerate(parents) for j in ix]
 small=[[j] for j in range(50)]+[list(pair) for pair in itertools.combinations(range(50),2)]
 protocol=dict(source=str(src),source_protocol_sha256=digest(src/'protocol.json'),population=old['population'],population_sha256=old['population_sha256'],architecture=old['architecture'],scenario=old['scenario'],n=len(G),names=old['names'],permutations=old['permutations'],permutation_seed=old['permutation_seed'],alpha=.05,
  design='All 50 singleton assays and all 1225 pairs. Matched removal of every member of each saved random panel at sizes5,10,20 (all200 orderings), plus each member of the full50 panel once. No new development. Panels sampled independently of these outcomes in the prior pilot.',
  outcomes={'standalone':'Exact causal marker detected by a single assay, p<=.05 after genome-wide calibration.','joint_only':'Pair detected; neither singleton detected under its own panel-specific genome-wide calibration. Descriptive joint-only detection, not a test of statistical interaction or synergy.','loss_on_removal':'Parent detected and identical panel minus one assay not detected. Report among detected parents as well as all removal contexts.','gain_on_removal':'Parent not detected and panel minus one assay detected.','full_pool_dependence':'Compare full50 with each full49 subset; non-detection in full49 does NOT establish that every smaller subset without that assay would fail.'},
  calibration='Each panel calibrated by its own 999-permutation genome-wide maximum using the SAME row permutations as the panel-size pilot. An additional sensitivity analysis uses the maximum across all1275 singletons/pairs AND the genome. No full-family correction for deletion comparisons. No strong FWER or interaction-test claim. Threshold classifications have finite permutation precision.',
  interpretation='Conditional on one fixed population. Includes control and redundant measurements. Assay selectivity across loci differs from locus dependence on an assay. Pair-only effects can arise from suppression, correlated noise and dimensionality, not only mechanistic interaction. No independent confirmation or assertion of universal necessity.',
  removal_sizes=sizes+[50],parent_count=len(parents),deletion_count=len(children),source_hashes={str(p.resolve()):digest(p) for p in [Path(__file__),Path(__file__).with_name('score.c'),Path(__file__).with_name('score.dylib')]})
 if (out/'protocol.json').exists():assert read(out/'protocol.json')==protocol
 else:
  dump(out/'protocol.json',protocol);dump(out/'panels.json',dict(small=small,parents=parents,parent_metadata=meta,children=children))
 for label,ps,cs in [('singletons_pairs',small,[]),('removals',parents,children)]:
  path=out/f'{label}.npz'
  if path.exists():continue
  lod,null,ranks,checks=mapping(G,Y,ps,cs,old['permutation_seed'],old['permutations'],label)
  if label=='removals':
   prior=np.load(src/'mapping.npz');loerr=nuerr=0
   for j,md in enumerate(meta):
    loerr=max(loerr,float(np.max(abs(lod[:,j]-prior['lod'][:,md['ordering']-1,md['source_size_index']]))))
    nuerr=max(nuerr,float(np.max(abs(null[:,j]-prior['null_maxima'][:,md['ordering']-1,md['source_size_index']]))))
   assert loerr<1e-6 and nuerr<1e-6,(loerr,nuerr)
   checks.update(saved_parent_LOD_max_error=loerr,saved_parent_null_max_error=nuerr)
  np.savez_compressed(path,lod=lod,null_maxima=null,ranks=ranks);dump(out/f'{label}_checks.json',checks)
  print('COMPLETE',label,checks,flush=True)
if __name__=='__main__':main()
