"""Resumable, paper-specific regeneration. References are read ONLY by validate()."""
import argparse, csv, hashlib, json, os, platform, shutil, subprocess, sys, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from . import observations

ROOT=Path(__file__).resolve().parents[1]

def digest(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def atomic_json(p,x):
 p=Path(p);tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(x,indent=2)+'\n');tmp.replace(p)

def atomic_npz(p,**x):
 p=Path(p);tmp=p.with_suffix('.tmp')
 with tmp.open('wb') as f:np.savez_compressed(f,**x)
 tmp.replace(p)

def atomic_npy(p,x):
 p=Path(p);tmp=p.with_suffix('.tmp')
 with tmp.open('wb') as f:np.save(f,x)
 tmp.replace(p)

class Run:
 def __init__(self,config,out,workers):
  self.cfg=json.loads(config.read_text());self.out=out;self.workers=workers
  out.mkdir(parents=True,exist_ok=True)
  sources=[*sorted((ROOT/'simulator').glob('*.py')),*sorted((ROOT/'simulator').glob('*.c')),*sorted((ROOT/'pipeline').glob('*.py')),ROOT/'scripts/from_seed.py']
  identity={'configuration':self.cfg,'sources':{str(p.relative_to(ROOT)):digest(p) for p in sources},'numpy':np.__version__}
  stamp=out/'run_identity.json'
  if stamp.exists() and json.loads(stamp.read_text())!=identity:
   raise RuntimeError('Configuration, scientific code or NumPy changed. Use a fresh output directory; old checkpoints cannot be silently reused.')
  atomic_json(stamp,identity)
  self.log=out/'stages.json';self.stages=json.loads(self.log.read_text()) if self.log.exists() else {}
  cache=out/'solver';cache.mkdir(exist_ok=True)
  for p in (ROOT/'simulator').iterdir():
   if p.suffix in ('.py','.c'):
    q=cache/p.name
    if not q.exists() or digest(q)!=digest(p):shutil.copy2(p,q)
  sys.path.insert(0,str(cache))
  import simulate_population as sim
  import measurement_benchmark as mb
  import panel
  self.sim,self.mb,self.panel=sim,mb,panel
  self.check_config()
  self.mask,self.nbr=sim.geometry(self.cfg['biology']['grid_width'])
  self.fn=sim.build_solver();self.ages=np.array(self.cfg['ages'],dtype=float)
  observations.configure(self.fn,self.mask,self.nbr,panel.TIMES)
  meta={'python':sys.version,'numpy':np.__version__,'platform':platform.platform(),'workers':workers,'compiler':subprocess.check_output(['cc','--version'],text=True).splitlines()[0]}
  atomic_json(out/'environment.json',meta)
 def check_config(self):
  c=self.cfg;b=c['biology'];s=self.sim
  # Version 1 deliberately supports the frozen development protocol only.
  # Fail clearly rather than silently ignoring unsupported settings.
  assert c['schema_version']==1 and c['cohort']=='development'
  assert c['individuals']==1000 and c['sample_sizes']==[100,250,500,1000]
  assert c['seed']==2027100700+c['population']
  assert c['genome']=={'chromosomes':10,'markers_per_chromosome':100,'interval_cM':1,'segregation':'F2; Haldane crossover model'}
  assert b['parameter_order']==s.PARAMS and b['base_parameters']==s.BASE.tolist()
  for key,source in [('causal_markers_zero_based','marker'),('causal_parameter_order','parameter'),('additive_log_effects','additive'),('dominance_log_effects','dominance')]:assert b[key]==[q[source] for q in s.CAUSAL]
  assert b['environment_log_sd_parameter_order']==[.04,.015,.005,.005,.005,.005]
  assert b['grid_width']==40 and b['active_sites']==1020 and b['boundary']=='no flux'
  assert b['initial_noise']==.02 and b['development_step_scale']==1.
  assert c['ages']==list(range(0,121,5))
  assert c['assays']['panel']=='v1.0.0' and c['assays']['extension_acquisition']=='ideal'
  assert c['assays']['pulse_times']==self.panel.TIMES.tolist() and c['assays']['pulse_relative_V']==.05 and c['assays']['pulse_step_scale']==.05
  assert c['subsampling']=={'anchor_size':250,'anchor_seed':[2027100700,c['population'],81,250],'remainder_seed':[c['seed'],5050]}
  assert c['mapping']['seed_prefix']==[c['seed'],50100]
  assert c['mapping']['permutations']==999 and c['mapping']['alpha']==.05 and c['mapping']['variance_cutoff']==1e-10
 def done(self,key):
  if key not in self.stages:return False
  for rel,expected in self.stages[key]['files'].items():
   p=self.out/rel
   if not p.exists() or digest(p)!=expected:raise RuntimeError(f'Checkpoint integrity failure: {p}; investigate before resuming.')
  return True
 def record(self,key,files,start):
  self.stages[key]={'seconds':round(time.perf_counter()-start,3),'files':{str(p.relative_to(self.out)):digest(p) for p in files}}
  atomic_json(self.log,self.stages)
 def genetics(self):
  if self.done('genetics'):return
  start=time.perf_counter();c=self.cfg;g=self.sim.genome(c['individuals'],c['seed']);p,e=self.sim.parameters(g,c['seed'])
  ix=np.random.default_rng(np.random.SeedSequence(c['subsampling']['anchor_seed'])).choice(len(g),250,replace=False)
  rest=np.setdiff1d(np.arange(len(g)),ix);rng=np.random.default_rng(np.random.SeedSequence(c['subsampling']['remainder_seed']))
  order=np.r_[ix,rng.permutation(rest)]
  dest=self.out/'genetics.npz';atomic_npz(dest,genotypes=g,parameters=p,expression=e,subsample_order=order,seed=c['seed'])
  self.record('genetics',[dest],start);print('Generated genotypes, parameters and nested sample order from seeds.',flush=True)
 def chunks(self):
  c=self.cfg
  return [(lo,min(lo+c['chunk_size'],c['individuals'])) for lo in range(0,c['individuals'],c['chunk_size'])]
 def simulate(self):
  self.genetics();p=np.load(self.out/'genetics.npz')['parameters'];c=self.cfg
  d=self.out/'fields';d.mkdir(exist_ok=True)
  for lo,hi in self.chunks():
   key=f'fields_{lo:04}_{hi:04}'
   if self.done(key):continue
   start=time.perf_counter()
   def one(i):return self.sim.run_one(self.fn,p[i],self.mask,self.nbr,self.ages,c['seed'],i)
   with ThreadPoolExecutor(max_workers=self.workers) as pool:fields=np.stack(list(pool.map(one,range(lo,hi))))
   dest=d/f'{lo:04}_{hi:04}.npy';atomic_npy(dest,fields);self.record(key,[dest],start)
   print(f'Development {hi}/1000 ({time.perf_counter()-start:.1f}s/chunk)',flush=True)
 def measure(self):
  self.simulate();g=np.load(self.out/'genetics.npz');p=g['parameters'];d=self.out/'extensions';d.mkdir(exist_ok=True)
  for lo,hi in self.chunks():
   key=f'extensions_{lo:04}_{hi:04}'
   if self.done(key):continue
   start=time.perf_counter();f=np.load(self.out/'fields'/f'{lo:04}_{hi:04}.npy')
   def one(i):
    small=np.ascontiguousarray(f[i-lo][:,:,self.mask],dtype=float)
    return np.stack([observations.extensions(s,p[i]) for s in small])
   with ThreadPoolExecutor(max_workers=self.workers) as pool:extra=np.stack(list(pool.map(one,range(lo,hi))))
   dest=d/f'{lo:04}_{hi:04}.npy';atomic_npy(dest,extra);self.record(key,[dest],start)
   print(f'Pulse/dynamic measurements {hi}/1000 ({time.perf_counter()-start:.1f}s/chunk)',flush=True)
  if self.done('measurements'):return
  start=time.perf_counter();fields=np.concatenate([np.load(self.out/'fields'/f'{lo:04}_{hi:04}.npy') for lo,hi in self.chunks()])
  extra=np.concatenate([np.load(d/f'{lo:04}_{hi:04}.npy') for lo,hi in self.chunks()])
  base=observations.baseline_over_time(fields,self.mask,g['expression'],self.ages,self.cfg['seed'],self.mb.observe,self.mb.NAMES)
  dest=self.out/'measurements.npz'
  atomic_npz(dest,genotypes=g['genotypes'],parameters=p,measurements=np.concatenate([base,extra],axis=2),names=np.array(self.mb.NAMES+self.panel.NEW_NAMES),times=self.ages,seed=self.cfg['seed'],subsample_order=g['subsample_order'])
  self.record('measurements',[dest],start);print('All 50 measurements assembled at 25 ages.',flush=True)
 def mapping(self,n):
  if not self.done('measurements'):raise RuntimeError('Run measure before mapping.')
  key=f'mapping_n{n}'
  if self.done(key):return
  start=time.perf_counter();z=np.load(self.out/'measurements.npz');ix=z['subsample_order'][:n];G=z['genotypes'][ix]
  flat=z['measurements'][ix].reshape(n,-1);available=np.isfinite(flat).all(0);variable=np.zeros(1250,bool);variable[available]=flat[:,available].std(0)>self.cfg['mapping']['variance_cutoff'];cols=np.flatnonzero(variable)
  C=flat[:,cols]-flat[:,cols].mean(0);C/=np.linalg.norm(C,axis=0)
  x=G.astype(float)-1;d=(G==1).astype(float);x-=x.mean(0);d-=d.mean(0);x/=np.linalg.norm(x,axis=0);d-=x*np.sum(x*d,axis=0);d/=np.linalg.norm(d,axis=0)
  Q=np.ascontiguousarray(np.r_[x.T,d.T]);assert np.isfinite(Q).all()
  def score(Y):
   dot=Q@Y;r2=dot[:1000]**2+dot[1000:]**2
   return -.5*n*np.log10(np.maximum(1-r2,1e-15))
  L=score(C);B=self.cfg['mapping']['permutations'];rng=np.random.default_rng(np.random.SeedSequence([*self.cfg['mapping']['seed_prefix'],n]))
  # Generate all orders deterministically before chunking: restart never shifts the RNG stream.
  orders=np.array([rng.permutation(n) for _ in range(B)])
  checkpoint=self.out/f'permutations_n{n}';checkpoint.mkdir(exist_ok=True);null=np.empty(B)
  for lo in range(0,B,25):
   hi=min(lo+25,B);part=checkpoint/f'{lo:04}_{hi:04}.npy';pkey=f'permutations_n{n}_{lo:04}_{hi:04}'
   if self.done(pkey):null[lo:hi]=np.load(part);continue
   tick=time.perf_counter()
   for b in range(lo,hi):null[b]=score(C[orders[b]]).max()
   atomic_npy(part,null[lo:hi]);self.record(pkey,[part],tick)
   print(f'Mapping n={n}: permutations {hi}/{B} ({time.perf_counter()-tick:.1f}s/chunk)',flush=True)
  markers=self.cfg['biology']['causal_markers_zero_based'];adj=np.full((6,1250),np.nan)
  adj[:,cols]=(1+(null[:,None,None]>=L[markers][None]).sum(0))/(B+1);adj[:,available&~variable]=1
  allL=np.full((1000,1250),np.nan,dtype=np.float32);allL[:,cols]=L;allL[:,available&~variable]=0
  errors=[]
  for q,m in enumerate(markers):
   col=cols[np.linspace(0,len(cols)-1,6,dtype=int)[q]];y=flat[:,col];D=np.c_[np.ones(n),G[:,m]-1,G[:,m]==1];fit=D@np.linalg.lstsq(D,y,rcond=None)[0]
   lod=.5*n*np.log10(np.sum((y-y.mean())**2)/np.sum((y-fit)**2));errors.append(abs(lod-L[m,np.where(cols==col)[0][0]]))
  assert max(errors)<1e-6,errors
  dest=self.out/f'mapping_n{n}.npz'
  atomic_npz(dest,genome_lod=allL.reshape(1000,25,50),causal_adjusted_p=adj.T.reshape(25,50,6),causal_lod=allL[markers].T.reshape(25,50,6),permutation_maxima=null,available=available.reshape(25,50),selected_indices=ix,n=n,seed=z['seed'],OLS_error=max(errors),elapsed=time.perf_counter()-start)
  self.record(key,[dest],start);print(f'Mapping n={n} complete.',flush=True)
 def summarize(self):
  dest=self.out/'summary.csv';loci=self.cfg['biology']['causal_parameter_order'];names=np.load(self.out/'measurements.npz')['names']
  with dest.open('w',newline='') as f:
   w=csv.writer(f);w.writerow(['population','n','age','measurement','locus','lod','adjusted_p','detected'])
   for n in self.cfg['sample_sizes']:
    z=np.load(self.out/f'mapping_n{n}.npz')
    for t,age in enumerate(self.ages):
     for m,name in enumerate(names):
      for l,locus in enumerate(loci):
       p=z['causal_adjusted_p'][t,m,l]
       w.writerow([self.cfg['population'],n,age,name,locus,z['causal_lod'][t,m,l],p,'' if not np.isfinite(p) else int(p<=self.cfg['mapping']['alpha'])])
  os.environ.setdefault('MPLCONFIGDIR',str(self.out/'plot_cache'))
  import matplotlib
  matplotlib.use('Agg')
  import matplotlib.pyplot as plt
  fig,axs=plt.subplots(1,4,figsize=(13,3),sharey=True,layout='constrained')
  for ax,n in zip(axs,self.cfg['sample_sizes']):
   z=np.load(self.out/f'mapping_n{n}.npz');p=z['causal_adjusted_p'];count=(p<=.05).sum(2).astype(float);count[~z['available']]=np.nan
   for name in ['mean_v','u_cv','joint_U2V','mean_green']:
    ax.plot(self.ages,count[:,list(names).index(name)],label=name)
   ax.set(xlabel='Developmental time',title=f'n = {n}',ylim=(-.2,6.2),yticks=range(7))
  axs[0].set_ylabel('Causal loci detected');axs[-1].legend(fontsize=7)
  fig.savefig(self.out/'recovery.png',dpi=180);fig.savefig(self.out/'recovery.svg');plt.close(fig)
 def validate(self, validate_archive=False):
  # Reference comparisons are downstream diagnostics, never inputs to generation or mapping.
  rep=self.cfg['population'];checks={}
  def compare(label,a,b,rtol=0,atol=0):
   a=np.asarray(a);b=np.asarray(b)
   np.testing.assert_allclose(a,b,rtol=rtol,atol=atol,equal_nan=True)
   finite=np.isfinite(a)&np.isfinite(b);err=float(np.max(abs(a[finite].astype(float)-b[finite].astype(float)))) if finite.any() else 0.
   checks[label]={'passed':True,'max_absolute_difference':err,'rtol':rtol,'atol':atol}
  required=['genetics','measurements',*[f'mapping_n{n}' for n in self.cfg['sample_sizes']]]
  for lo,hi in self.chunks():
   required.extend(f'{prefix}_{lo:04}_{hi:04}' for prefix in ('fields','extensions'))
  for key in required:
   if not self.done(key):raise RuntimeError(f'Incomplete developmental stage: {key}')
  z=np.load(self.out/'measurements.npz')
  if validate_archive:
   ref=np.load(ROOT/f'data/raw/development/measurements_{rep:02}.npz')
   for key in ['genotypes','parameters','subsample_order','times']:compare(key,z[key],ref[key])
   assert np.array_equal(z['names'],ref['names'])
   compare('all_50_measurements_all_25_ages',z['measurements'],ref['measurements'],rtol=1e-7,atol=1e-7)
   e=np.load(ROOT/f'data/raw/extended-panel-validation/populations/endpoint_fields_{rep:02}.npz')
   fields=np.concatenate([np.load(self.out/'fields'/f'{lo:04}_{hi:04}.npy')[:,-1][:,:,self.mask] for lo,hi in self.chunks()])
   compare('endpoint_fields',fields,e['fields'],rtol=1e-7,atol=1e-7)
  f=np.load(self.out/'fields'/'0000_0020.npy');initial=np.ascontiguousarray(f[0,-1][:,self.mask],dtype=float)
  ideal,A=observations.extensions(initial,z['parameters'][0],return_raw=True)
  frozen=self.panel.extended(A[None],z['parameters'][:1],self.mask,123,124)['ideal'][0]
  compare('extension_port_vs_frozen_observer',ideal,frozen,rtol=1e-7,atol=1e-7)
  atomic_json(self.out/'completion.json',{'population':rep,'checks':checks})
  if not validate_archive:return
  for n in self.cfg['sample_sizes']:
   a=np.load(self.out/f'mapping_n{n}.npz');b=np.load(ROOT/f'data/raw/development/mapping_{rep:02}_n{n}.npz')
   for key in ['selected_indices','available']:compare(f'n{n}_{key}',a[key],b[key])
   for key in ['genome_lod','causal_lod','permutation_maxima']:compare(f'n{n}_{key}',a[key],b[key],rtol=1e-6,atol=2e-5)
   compare(f'n{n}_adjusted_p',a['causal_adjusted_p'],b['causal_adjusted_p'],atol=0)
   compare(f'n{n}_detection_decisions',a['causal_adjusted_p']<=.05,b['causal_adjusted_p']<=.05)
  atomic_json(self.out/'validation.json',{'status':'passed','configuration':self.cfg,'checks':checks})
  print('VALIDATED: regenerated population, observations, all four calibrated scans and detection decisions.',flush=True)

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,default=ROOT/'configs/development_population_01.json');p.add_argument('--out',type=Path,default=ROOT/'build/from_seed/development_01');p.add_argument('--workers',type=int,default=4)
 p.add_argument('--validate-archive',action='store_true')
 p.add_argument('--stage',choices=['all','genetics','simulate','measure','map','summarize','validate'],default='all');p.add_argument('--n',type=int,choices=[100,250,500,1000]);args=p.parse_args()
 if args.workers<1:p.error('workers must be positive')
 run=Run(args.config.resolve(),args.out.resolve(),args.workers)
 if args.stage in ['genetics','simulate','measure']:getattr(run,args.stage)()
 if args.stage=='all':run.measure()
 if args.stage in ['map','all']:
  for n in ([args.n] if args.n else run.cfg['sample_sizes']):run.mapping(n)
 if args.stage in ['summarize','all']:run.summarize()
 if args.stage in ['validate','all']:run.validate(args.validate_archive)

if __name__=='__main__':main()
