"""Shared runtime, checkpoint integrity and exact frozen simulation adapters."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import ctypes,hashlib,json,os,platform,subprocess,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
CACHE=ROOT/'build/native';CACHE.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(ROOT/'simulator'))
import simulate_population as sim
from measurement_benchmark import observe,DENSE_TIMES
from panel import extended,TIMES,NAMES
BASE=sim.BASE;ENV_SD=np.array([.04,.015,.005,.005,.005,.005])
MASK,NBR=sim.geometry(40);NC=int(MASK.sum())

def digest(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def write_json(p,v):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(v,indent=2)+'\n');tmp.replace(p)
def save_npz(p,**kw):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_suffix('.tmp')
 with tmp.open('wb') as f:np.savez_compressed(f,**kw)
 tmp.replace(p)
def compile_kernel(name):
 source=ROOT/f'workflows/kernels/{name}.c';suffix='.dylib' if sys.platform=='darwin' else '.so'
 dest=CACHE/f'{name}_{digest(source)[:16]}{suffix}'
 if not dest.exists():
  tmp=dest.with_suffix('.tmp'+suffix)
  subprocess.run(['cc','-O3','-std=c99','-shared','-fPIC',str(source),'-o',str(tmp),'-lm'],check=True);tmp.replace(dest)
 return dest

def marker_basis(G):
 x=G.astype(float)-1;d=(G==1).astype(float);x-=x.mean(0);d-=d.mean(0);x/=np.linalg.norm(x,axis=0);d-=x*np.sum(x*d,axis=0);d/=np.linalg.norm(d,axis=0)
 return np.ascontiguousarray(np.r_[x.T,d.T])

class Store:
 def __init__(self,name,config,sources):
  self.out=ROOT/'build/from_seed'/name;self.out.mkdir(parents=True,exist_ok=True)
  source_paths=[Path(__file__),*sources,*sorted((ROOT/'simulator').glob('*.py')),*sorted((ROOT/'workflows/kernels').glob('*.c'))]
  identity={'config':config,'sources':{str(p.relative_to(ROOT)):digest(p) for p in source_paths},'numpy':np.__version__}
  ip=self.out/'identity.json'
  if ip.exists() and json.loads(ip.read_text())!=identity:raise RuntimeError(f'Changed workflow/configuration: {self.out}. Preserve this run and choose a new version before recomputation.')
  write_json(ip,identity);self.path=self.out/'stages.json';self.stages=json.loads(self.path.read_text()) if self.path.exists() else {}
 def done(self,key):
  if key not in self.stages:return False
  for rel,h in self.stages[key]['outputs'].items():
   p=self.out/rel
   if not p.exists() or digest(p)!=h:raise RuntimeError(f'Checkpoint integrity failure: {p}')
  return True
 def record(self,key,paths,start):
  self.stages[key]={'seconds':time.perf_counter()-start,'outputs':{str(p.relative_to(self.out)):digest(p) for p in paths}}
  write_json(self.path,self.stages)

def check_array(checks,name,a,b,rtol=1e-7,atol=1e-7):
 a=np.asarray(a);b=np.asarray(b);np.testing.assert_allclose(a,b,rtol=rtol,atol=atol,equal_nan=True)
 good=np.isfinite(a)&np.isfinite(b)
 checks[name]={'max_absolute_error':float(np.max(abs(a[good].astype(float)-b[good].astype(float)))) if good.any() else 0.,'rtol':rtol,'atol':atol}

_FN=None
def solver():
 global _FN
 if _FN is None:
  lib=ctypes.CDLL(str(compile_kernel('development')));f=lib.simulate;ptr=np.ctypeslib.ndpointer
  f.argtypes=[ctypes.c_int,ptr(np.int32,flags='C_CONTIGUOUS'),ptr(np.float64,flags='C_CONTIGUOUS'),ptr(np.float64,flags='C_CONTIGUOUS'),ctypes.c_int,ptr(np.float64,flags='C_CONTIGUOUS'),ctypes.c_double,ptr(np.float64,flags='C_CONTIGUOUS')];f.restype=ctypes.c_int;_FN=f
 return _FN

def development_one(p,seed,i):
 f=solver();u=(p[0]+p[1])/p[3];v=p[1]/(p[2]*u*u)
 rng=np.random.default_rng(np.random.SeedSequence([int(seed),2,int(i),0]));init=np.array([u,v])[:,None]*(1+rng.uniform(-.02,.02,(2,NC)))
 pars=np.r_[p,0.].astype(float);arr=np.empty((len(DENSE_TIMES),2,NC))
 for retry in range(5):
  status=f(NC,NBR,pars,init,len(DENSE_TIMES),DENSE_TIMES,1./(2**retry),arr)
  if status==0:break
 if status:raise RuntimeError(f'Nonpositive/nonfinite development: individual {i}, seed {seed}')
 return arr.astype(np.float32),retry

def molecular_pair(P,seed,workers=3):
 solver()
 def one(i):
  arr,retry=development_one(P[i],seed,i);u,v=arr[-1].astype(float)
  return [u.mean(),np.exp(-.45*u-.15*v).mean()],[u.std()/u.mean(),v.mean(),(P[i,0]+P[i,1])/P[i,3],P[i,0]+P[i,1]-P[i,3]*u.mean(),retry]
 with ThreadPoolExecutor(max_workers=workers) as pool:out=list(pool.map(one,range(len(P))))
 return np.array([v[0] for v in out]),np.array([v[1] for v in out])

def panel_observations(P,seed,workers=3):
 """Frozen ideal/limited 50-panel at t120; no non-paper model misspecification."""
 fn=solver();n=len(P);F=np.full((n,4,2,40,40),np.nan,np.float32);H=np.empty((n,len(DENSE_TIMES)))
 def one(i):
  arr,_=development_one(P[i],seed,i);u=arr[:,0].astype(float)
  return arr[[0,4,23,24]],u.std(1)/u.mean(1)
 with ThreadPoolExecutor(max_workers=workers) as pool:
  for i,(f,h) in enumerate(pool.map(one,range(n))):F[i][:,:,MASK]=f;H[i]=h
 B,_=observe(F,MASK,P[:,:2]/BASE[:2],H,seed)
 initial=np.ascontiguousarray(F[:,-1][:,:,MASK],dtype=float);delta=.05*initial[:,1].mean(1)
 A=np.empty((n,2,len(TIMES),2,NC))
 def branch(i):
  p=np.r_[P[i],0.].astype(float);out=np.empty((2,len(TIMES),2,NC))
  for b in range(2):
   state=initial[i].copy();state[1]+=b*delta[i]
   if fn(NC,NBR,p,state,len(TIMES),TIMES,.05,out[b]):raise RuntimeError('Pulse simulation failed')
  return out
 with ThreadPoolExecutor(max_workers=workers) as pool:
  for i,a in enumerate(pool.map(branch,range(n))):A[i]=a
 ext=extended(A,P,MASK,np.random.SeedSequence([seed,70]),np.random.SeedSequence([seed,71]))
 return np.stack([np.c_[B,ext[s]] for s in ['ideal','limited']])
