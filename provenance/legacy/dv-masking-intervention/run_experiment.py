"""Paired genetic-background intervention and conditional noise prediction."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import sys,json,importlib.util,hashlib,time
import numpy as np
ROOT=Path(__file__).resolve().parents[3];O=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('dv_mechanism',ROOT/'outputs/dv-complementarity-mechanism/code/study.py');D=importlib.util.module_from_spec(spec);spec.loader.exec_module(D)
def dump(p,x):Path(p).write_text(json.dumps(x,indent=2)+'\n')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def initialize():
 if (O/'protocol.json').exists():return json.loads((O/'protocol.json').read_text())
 old=json.loads((ROOT/'outputs/dv-complementarity-mechanism/protocol.json').read_text())
 source=[Path(__file__),Path(D.__file__),Path(D.S.__file__),Path(D.S.I.__file__),Path(D.M.__file__),Path(D.S.I.__file__).with_name('assumed_solver.c')]
 p=dict(question='Does removing and restoring b/mu genetic variation change the advantage of U-plus-green, and does independent U error add the predicted residual variance?',architecture=old['architectures'][0],beta=old['beta'],reference_sd=old['reference_sd'],n=250,seeds=list(range(2028181001,2028181021)),scales=[0,.5,1,2],noise_levels=[0,.025,.05,.075,.1,.125,.15,.2,.25,.35,.5,.75,1],permutations=999,permutation_seed=2028185000,noise_repeats=200,
 design='20 new matched F2 population sets. Multiply only b and mu columns of the genetic coefficient matrix by0,0.5,1,2; their expected genetic log variances scale as0,0.25,1,4. Same genomes, all other genetic effects (including Dv), environmental log offsets and relative initial-noise streams. t120, frozen beta; no equal-total-variance adjustment. Environmental b/mu variation remains at scale0.',
 calibration='Background primary: maximum over1000 markers and all16 scale-by-test combinations (U,green,joint,residual). Noise: separate maximum over1000 markers and52 noise-by-test combinations at scale1. Per-panel and within-condition four-test results secondary. Shared999 permutations, finite p=(1+exceedances)/1000. Exact Dv marker. These are separate experiment families, not one combined significance claim.',
 noise='Independent Gaussian error added only to meanU, SD=noise_level*original pilot SD(meanU); no clipping, no error in green. One normal draw per new population shared across noise levels for genome mapping.200 separate normal draws per population for conditional moment checks; independent of the mapping-noise draw. Paired levels are not independent observations.',
 prediction='For each clean scale1 population, freeze residual r=green-beta*U and genotype design X=[1,dosage,heterozygosity]. Let TSS0, SSE0 be centered total and residual sums of squares. Independent error variance tau2=beta²*sigmaU² gives exact conditional expectations E[TSS]=TSS0+(n-1)*tau2, E[SSE]=SSE0+(n-rankX)*tau2, E[SSB]=SSB0+(rankX-1)*tau2. Ratios of these expectations and their plug-in LOD are approximations to mean R2/LOD, not exact expectations. Structural genotype means remain unchanged in expectation; chance in-sample fitted signal increases.',
 power='Primary discovery uses actual genome permutations, not an analytic power claim. Conditional repeat-noise detection uses each mapping run\'s frozen noise-family cutoff; it describes repeated error draws on those same clean organisms with a fixed cutoff, not independent population power or recalibration per draw. No Gaussian biological-residual assumption or fitted noise-response curve.',
 hypotheses=['Removing b/mu genetic variation increases green-alone discovery and reduces the advantage of the pair.','Restoring/increasing b/mu variation degrades green-alone recovery; frozen adjustment protects over a finite range but may fail as geometry becomes nonlinear.','Added U error raises adjusted-readout residual sum of squares by the specified amount and reduces calibrated discovery.'],
 uncertainty='20 independent matched population sets under one architecture. Show paired results, genotype means, between-genotype and within-genotype variance, background development and correlation. Wilson bounds pointwise across populations; Monte Carlo repetitions quantify error-draw variability conditional on each saved population, not extra biological replication.',source_hashes={str(x.relative_to(ROOT)):sha(x) for x in source})
 dump(O/'protocol.json',p);return p

def build_features(Y,beta):return np.c_[Y[:,0],Y[:,1],Y[:,1]-beta*Y[:,0]]
def run(p):
 a=p['architecture'];B=np.array(a['B']);n=p['n'];folder=O/'populations';folder.mkdir(exist_ok=True);l=int(np.flatnonzero(B[:,5])[0]);marker=a['markers'][l]
 for seed in p['seeds']:
  dest=folder/f'{seed}.npz'
  if dest.exists():continue
  start=time.time();G=D.S.T.genome(n,seed);Xg=G[:,a['markers']].astype(float)-1;rng=np.random.default_rng(np.random.SeedSequence([seed,1]));env=rng.normal(size=(n,6))*D.S.ENV_SD;allP=[];allY=[];alldiag=[]
  for scale in p['scales']:
   bb=B.copy();bb[:,[1,3]]*=scale;P=np.exp(np.log(D.S.BASE)+Xg@bb+env);Y,diag=D.simulate(P,np.repeat(seed,n),np.arange(n));allP.append(P);allY.append(Y);alldiag.append(diag)
  allP=np.stack(allP);allY=np.stack(allY);alldiag=np.stack(alldiag)
  assert np.array_equal(allP[0,:,[0,2,4,5]],allP[2,:,[0,2,4,5]])
  features=[];panels=[]
  for Y in allY:
   off=len(features);features.extend(build_features(Y,p['beta']).T);panels.extend([[off],[off+1],[off,off+1],[off+2]])
  lod,null,ranks,checks=D.M.mapping(G,np.stack(features,axis=1),panels,[],p['permutation_seed'],999,f'{seed} background')
  Y=allY[2];eps=np.random.default_rng(np.random.SeedSequence([seed,80])).normal(size=n);features=[];panels=[]
  for level in p['noise_levels']:
   noisy=Y.copy();noisy[:,0]+=level*p['reference_sd'][0]*eps;off=len(features);features.extend(build_features(noisy,p['beta']).T);panels.extend([[off],[off+1],[off,off+1],[off+2]])
  nlod,nnull,nranks,nchecks=D.M.mapping(G,np.stack(features,axis=1),panels,[],p['permutation_seed'],999,f'{seed} noise')
  # Exact clean-baseline cross-engine/run consistency.
  assert np.max(abs(lod[:,8:12]-nlod[:,:4]))<1e-7
  assert np.max(abs(null[:,8:12]-nnull[:,:4]))<1e-7
  np.savez_compressed(dest,genotypes=G,parameters=allP,measurements=allY,diagnostics=alldiag,environment=env,lod=lod,null_maxima=null,noise_lod=nlod,noise_null_maxima=nnull,seed=seed)
  dump(dest.with_suffix('.checks.json'),dict(background=checks,noise=nchecks,seconds=time.time()-start));print('COMPLETE',seed,round(time.time()-start,1),flush=True)
 print('ALL COMPLETE',flush=True)
if __name__=='__main__':
 p=initialize()
 for f,h in p['source_hashes'].items():assert sha(ROOT/f)==h
 run(p)
