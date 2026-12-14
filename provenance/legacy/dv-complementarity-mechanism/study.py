"""Pilot-locked explanation and fresh validation of mean U + green reflectance."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import sys,json,hashlib,importlib.util,itertools,time
import numpy as np
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parents[3];OUT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'outputs/architecture-blind-selection/code'));import study as S
spec=importlib.util.spec_from_file_location('complementarity_engine',ROOT/'outputs/assay-complementarity-pilot/code/run.py');M=importlib.util.module_from_spec(spec);spec.loader.exec_module(M)
BANK=ROOT/'outputs/bayesian-panel-design-v1/validation';OLD=ROOT/'outputs/panel-recovery-validation';PARAMS=['a','b','k','mu','Du','Dv'];TIMES=np.arange(0.,121.,5.)
def read(p):return json.loads(Path(p).read_text())
def dump(p,x):Path(p).write_text(json.dumps(x,indent=2)+'\n')
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def saved(a,r):return np.load(BANK/f'{a["name"]}_{r}.npz')
def initialize():
 if (OUT/'protocol.json').exists():return read(OUT/'protocol.json')
 aa=[a for a in read(OLD/'protocol.json')['architectures'] if a['family']=='independent'];z=saved(aa[0],0);y=z['measurements'][1][:,[2,10]]
 beta=float(np.linalg.lstsq(np.c_[np.ones(len(y)),y[:,0]],y[:,1],rcond=None)[0][1]);idx=np.random.default_rng(2028171000).choice(250,24,replace=False)
 p=dict(status='Retrospective geometry; prospective frozen residual and sensitivity validation before new outcomes',architectures=aa,pilot='independent_1_0',beta=beta,reference_mean=y.mean(0).tolist(),reference_sd=y.std(0,ddof=1).tolist(),formula='R = mean_green - beta * mean_u; beta fitted only in pilot without genotype labels. Intercept immaterial to mapping.',fresh_seeds=list(range(2028172001,2028172011)),fresh_n=250,fresh_architecture='independent_1',noise_levels=[0,.1,.25,.5,1],noise_definition='Independent additive Gaussian error on mean U; SD = level * pilot SD(mean U). Same standard-normal draw reused across noise levels; green unchanged; no clipping.',perturbation=dict(background_indices=idx.tolist(),replicates=3,seed=2028173000,log_step=.02,half_step=.01,half_step_backgrounds=6,parameters=PARAMS,description='Paired plus/minus log-parameter interventions at 24 pilot backgrounds, 3 shared initial-noise realizations each; every kinetic change reinitializes its own homogeneous equilibrium with the same relative noise. Endpoint t120; fields rounded to float32 as frozen observations.'),mapping=dict(permutations=999,seed=2028174000,primary='noise0 four tests: meanU, green, joint pair, frozen residual; shared maximum over genome and these4',sensitivity='shared maximum over genome and all noise levels/tests plus independently shuffled-U pair/residual controls',target='exact Dv causal marker',scope='joint Wilks additive+dominance; no true genetic interaction test. Fresh populations repeat one architecture, not10 new architectures.'),hypotheses=['Frozen residual and joint pair improve Dv recovery relative to either singleton.','Dv moves primarily across the shared U–green trend; some kinetic variation moves along it.','Independent mean-U measurement error or shuffling degrades its usefulness.'],source_hashes={str(Path(__file__).relative_to(ROOT)):digest(Path(__file__)),str(Path(S.__file__).relative_to(ROOT)):digest(S.__file__),str(Path(S.I.__file__).relative_to(ROOT)):digest(S.I.__file__),str(Path(M.__file__).relative_to(ROOT)):digest(M.__file__),str(Path(S.I.__file__).with_name('assumed_solver.c').relative_to(ROOT)):digest(Path(S.I.__file__).with_name('assumed_solver.c'))},saved_population_hashes={f'{a["name"]}_{r}':digest(BANK/f'{a["name"]}_{r}.npz') for a in aa for r in [0,1]})
 dump(OUT/'protocol.json',p);return p
FN=None
def simulate(P,seeds,ids,step=1.):
 global FN
 if FN is None:FN=S.I.build_assumed_solver()
 def one(q):
  i,p=q;u=(p[0]+p[1])/p[3];v=p[1]/(p[2]*u*u);rng=np.random.default_rng(np.random.SeedSequence([int(seeds[i]),2,int(ids[i]),0]));init=np.array([u,v])[:,None]*(1+rng.uniform(-.02,.02,(2,S.T.NC)));arr=np.empty((len(TIMES),2,S.T.NC));pars=np.r_[p,0.].astype(float)
  for retry in range(5):
   status=FN(S.T.NC,S.T.NBR,pars,init,len(TIMES),TIMES,step/(2**retry),arr)
   if status==0:break
  assert status==0
  f=arr[-1].astype(np.float32).astype(float);U,V=f
  obs=np.array([U.mean(),np.exp(-.45*U-.15*V).mean()]);steady=(p[0]+p[1])/p[3];rate=p[0]+p[1]-p[3]*U.mean()
  return obs,np.array([U.std()/U.mean(),V.mean(),steady,rate,retry])
 with ThreadPoolExecutor(max_workers=3) as ex:a=list(ex.map(one,enumerate(P)))
 return np.stack([x[0] for x in a]),np.stack([x[1] for x in a])
def r2(g,Y):
 X=np.c_[np.ones(len(g)),g.astype(float)-1,g==1];fit=X@np.linalg.lstsq(X,Y,rcond=None)[0];return 1-((Y-fit)**2).sum(0)/((Y-Y.mean(0))**2).sum(0)
def geometry(p):
 rows=[];small=read(ROOT/'outputs/assay-complementarity-pilot/panels.json')['small'];pi=small.index([2,10]);points=[]
 for a in p['architectures']:
  B=np.array(a['B']);l=int(np.flatnonzero(B[:,5])[0]);m=a['markers'][l]
  for rep in [0,1]:
   z=saved(a,rep);y=z['measurements'][1][:,[2,10]];g=z['genotypes'][:,m];res=y[:,1]-p['beta']*y[:,0];rs=r2(g,np.c_[y,res]);slope=np.polyfit(y[:,0],y[:,1],1)[0];zz=np.load(OLD/'populations'/f'{a["name"]}_{rep}'/'pairs.npz');lod=zz['causal_lod'][l,[2,10,pi]];null=zz['null_maxima'][:,[2,10,pi]];pv=(1+(null>=lod).sum(0))/1000;fp=(1+(zz['null_maxima'].max(1)>=lod[-1]).sum())/1000
   row=dict(architecture=a['name'],replicate=rep,marker=m,corr=float(np.corrcoef(y.T)[0,1]),slope=float(slope),U_R2=rs[0],green_R2=rs[1],residual_R2=rs[2],U_LOD=lod[0],green_LOD=lod[1],joint_LOD=lod[2],U_p=pv[0],green_p=pv[1],joint_p=pv[2],pair_family_p=fp,remaining_variance_fraction=float(np.var(res)/np.var(y[:,1])))
   rows.append(row)
   for i in range(len(y)):points.append(dict(architecture=a['name'],replicate=rep,individual=i,genotype=int(g[i]),U=y[i,0],green=y[i,1],residual=res[i]))
 pd.DataFrame(rows).to_csv(OUT/'saved_geometry.csv',index=False);pd.DataFrame(points).to_csv(OUT/'saved_points.csv',index=False)
 # Reproduce original observations before applying the simulator to interventions.
 a=p['architectures'][0];z=saved(a,0);ii=np.arange(10);Y,_=simulate(z['parameters'][ii],np.repeat(int(z['seed']),10),ii);err=float(np.max(abs(Y-z['measurements'][1][ii][:,[2,10]])));assert err<1e-12,err
 dump(OUT/'reproduction_check.json',dict(max_measurement_difference=err,organisms=10,passed=True))
def perturb(p):
 if (OUT/'perturbations.npz').exists():return
 z=saved(p['architectures'][0],0);ids=p['perturbation']['background_indices'];base=z['parameters'][ids];P=[];seeds=[];ind=[];meta=[]
 for bi,pars in enumerate(base):
  for rep in range(3):
   for h in ([.02,.01] if bi<6 else [.02]):
    for j in range(6):
     for sign in [-1,1]:
      pp=pars.copy();pp[j]*=np.exp(sign*h);P.append(pp);seeds.append(2028173000+rep);ind.append(bi);meta.append([bi,rep,j,h,sign])
 P=np.array(P);Y,diag=simulate(P,np.array(seeds),np.array(ind));np.savez_compressed(OUT/'perturbations.npz',parameters=P,measurements=Y,diagnostics=diag,metadata=np.array(meta))
 # Smaller integration step on a fixed subset, independent of outcomes.
 yy,_=simulate(P[:24],np.array(seeds[:24]),np.array(ind[:24]),step=.5)
 dump(OUT/'step_check.json',dict(n=24,max_absolute_difference=float(np.max(abs(yy-Y[:24]))),max_reference_SD_difference=float(np.max(abs((yy-Y[:24])/p['reference_sd'])))))
 print('PERTURBATIONS COMPLETE',len(P),flush=True)
def fresh(p):
 a=p['architectures'][0];B=np.array(a['B']);l=int(np.flatnonzero(B[:,5])[0]);marker=a['markers'][l];out=OUT/'fresh';out.mkdir(exist_ok=True)
 for seed in p['fresh_seeds']:
  dest=out/f'population_{seed}.npz'
  if dest.exists():continue
  G=S.T.genome(p['fresh_n'],seed);latent=(G[:,a['markers']].astype(float)-1)@B;rng=np.random.default_rng(np.random.SeedSequence([seed,1]));P=np.exp(np.log(S.BASE)+latent+rng.normal(size=latent.shape)*S.ENV_SD);Y,diag=simulate(P,np.repeat(seed,len(P)),np.arange(len(P)))
  eps=np.random.default_rng(np.random.SeedSequence([seed,99])).normal(size=len(P));columns=[];panels=[];labels=[]
  for lev in p['noise_levels']:
   u=Y[:,0]+lev*p['reference_sd'][0]*eps;green=Y[:,1];res=green-p['beta']*u;start=len(columns);columns.extend([u,green,res]);panels.extend([[start],[start+1],[start,start+1],[start+2]]);labels.extend([dict(noise=lev,test=x) for x in ['U','green','joint','residual']])
  shuf=np.random.default_rng(np.random.SeedSequence([seed,100])).permutation(len(P));start=len(columns);columns.extend([Y[shuf,0],Y[:,1],Y[:,1]-p['beta']*Y[shuf,0]]);panels.extend([[start,start+1],[start+2]]);labels.extend([dict(noise=-1,test=x) for x in ['shuffled_joint','shuffled_residual']])
  X=np.stack(columns,axis=1);lod,null,ranks,checks=M.mapping(G,X,panels,[],p['mapping']['seed'],999,str(seed));np.savez_compressed(dest,genotypes=G,parameters=P,measurements=Y,diagnostics=diag,all_measurements=X,lod=lod,null_maxima=null,ranks=ranks,labels=json.dumps(labels),seed=seed)
  dump(dest.with_suffix('.checks.json'),checks);print('FRESH COMPLETE',seed,flush=True)
def main():
 p=initialize()
 for path,h in p['source_hashes'].items():assert digest(ROOT/path)==h,(path,'changed after lock')
 geometry(p);perturb(p);fresh(p);print('ALL COMPLETE',flush=True)
if __name__=='__main__':main()
