"""Predeclared moment predictions and paired calibrated discovery summaries."""
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
O=Path(__file__).resolve().parents[1];ROOT=O.parents[1];p=json.loads((O/'protocol.json').read_text());tests=['U','green','joint','residual'];beta=p['beta'];scales=p['scales'];levels=p['noise_levels'];a=p['architecture'];B=np.array(a['B']);li=np.flatnonzero(B[:,5])[0];marker=a['markers'][li];n=p['n']
def dump(f,x):(O/f).write_text(json.dumps(x,indent=2)+'\n')
def wilson(k,n):
 z=1.96;t=k/n;d=1+z*z/n;h=z*np.sqrt(t*(1-t)/n+z*z/(4*n*n))/d;c=(t+z*z/(2*n))/d;return max(0,c-h),min(1,c+h)
def pv(score,null):return (1+(null[:,None]>=score).sum(0))/(len(null)+1)
background=[];noise=[];moments=[];genmeans=[];variance=[];development=[];errors=[];matching=[];deviations=[]
for seed in p['seeds']:
 f=O/'populations'/f'{seed}.npz';z=np.load(f);G=z['genotypes'];g=G[:,marker].astype(float);X=np.c_[np.ones(n),g-1,g==1];Q=np.linalg.qr(X)[0];rank=np.linalg.matrix_rank(X);assert rank==3
 P=z['parameters'];E=z['environment'];assert P.shape==(4,n,6)
 for i,s in enumerate(scales):
  bb=B.copy();bb[:,[1,3]]*=s;expected=np.exp(np.log(np.array([.1,.9,1.3,1.,.5,10.]))+(G[:,a['markers']].astype(float)-1)@bb+E);assert np.allclose(P[i],expected,rtol=1e-14,atol=1e-14)
  assert np.array_equal(P[i][:,[0,2,4,5]],P[2][:,[0,2,4,5]])
  Y=z['measurements'][i];V=np.c_[Y,Y[:,1]-beta*Y[:,0]];fit=Q@(Q.T@V);tss=((V-V.mean(0))**2).sum(0);sse=((V-fit)**2).sum(0);ssb=tss-sse
  for k,test in enumerate(['U','green','residual']):
   variance.append(dict(seed=seed,scale=s,test=test,total_variance=tss[k]/(n-1),between_genotype_variance=ssb[k]/(n-1),within_genotype_variance=sse[k]/(n-rank),R2=ssb[k]/tss[k],genotype2_minus0=float(V[g==2,k].mean()-V[g==0,k].mean())))
   for gg in [0,1,2]:genmeans.append(dict(seed=seed,scale=s,test=test,genotype=gg,count=int((g==gg).sum()),mean=float(V[g==gg,k].mean())))
  diag=z['diagnostics'][i];slope=np.polyfit(Y[:,0],Y[:,1],1)[0];development.append(dict(seed=seed,scale=s,correlation=np.corrcoef(Y.T)[0,1],slope=slope,mean_contrast=diag[:,0].mean(),pattern_fraction=(diag[:,0]>.05).mean(),meanU=Y[:,0].mean(),meanV=diag[:,1].mean(),mean_green=Y[:,1].mean(),mean_abs_rate_total=np.mean(abs(diag[:,3]))))
  lod=z['lod'][marker,i*4:(i+1)*4];globalp=pv(lod,z['null_maxima'].max(1));condp=pv(lod,z['null_maxima'][:,i*4:(i+1)*4].max(1))
  for j,t in enumerate(tests):background.append(dict(seed=seed,scale=s,test=t,LOD=lod[j],p=globalp[j],detected=int(globalp[j]<=.05),condition_p=condp[j],condition_detected=int(condp[j]<=.05)))
 # Repeated noise: exact conditional expectations given clean population.
 base=z['measurements'][2];r=base[:,1]-beta*base[:,0];fit=Q@(Q.T@r);tss0=np.sum((r-r.mean())**2);sse0=np.sum((r-fit)**2);ssb0=tss0-sse0
 rng=np.random.default_rng(np.random.SeedSequence([seed,81]));eps=rng.normal(size=(n,p['noise_repeats']));allnull=z['noise_null_maxima'].max(1)
 for i,lev in enumerate(levels):
  sig=lev*p['reference_sd'][0];tau2=(beta*sig)**2;y=r[:,None]-beta*sig*eps;center=y-y.mean(0);tss=(center*center).sum(0);proj=Q.T@y;sse=(y*y).sum(0)-(proj*proj).sum(0);ssb=tss-sse;assert np.min(sse)>0
  lodmc=.5*n*np.log10(tss/sse);detmc=pv(lodmc,allnull)<=.05
  T=tss0+(n-1)*tau2;W=sse0+(n-rank)*tau2;S=ssb0+(rank-1)*tau2;assert abs(T-W-S)<1e-10
  moments.append(dict(seed=seed,noise=lev,tau2=tau2,clean_TSS=tss0,clean_SSE=sse0,predicted_TSS=T,observed_mean_TSS=tss.mean(),predicted_SSE=W,observed_mean_SSE=sse.mean(),SSE_MC_SE=sse.std(ddof=1)/np.sqrt(len(sse)),predicted_SSB=S,observed_mean_SSB=ssb.mean(),predicted_R2_ratio=S/T,observed_mean_R2=np.mean(ssb/tss),plugin_LOD=.5*n*np.log10(T/W),observed_mean_LOD=lodmc.mean(),observed_LOD_p10=np.quantile(lodmc,.1),observed_LOD_p90=np.quantile(lodmc,.9),conditional_fixed_cutoff_detection=detmc.mean(),predicted_variance_added=tau2,observed_within_variance_added=(sse.mean()-sse0)/(n-rank),mean_class_shift_max=float(max(abs(y[g==gg].mean(0).mean()-r[g==gg].mean()) for gg in [0,1,2]))))
  lod=z['noise_lod'][marker,i*4:(i+1)*4];pp=pv(lod,allnull);cc=pv(lod,z['noise_null_maxima'][:,i*4:(i+1)*4].max(1))
  for j,t in enumerate(tests):noise.append(dict(seed=seed,noise=lev,test=t,LOD=lod[j],p=pp[j],detected=int(pp[j]<=.05),condition_p=cc[j],condition_detected=int(cc[j]<=.05)))
 errors.append(json.loads(f.with_suffix('.checks.json').read_text()))
bg=pd.DataFrame(background);no=pd.DataFrame(noise);mo=pd.DataFrame(moments);va=pd.DataFrame(variance);de=pd.DataFrame(development)
for name,df in [('background_population_results',bg),('noise_population_results',no),('noise_moment_predictions',mo),('genotype_means',pd.DataFrame(genmeans)),('background_variance_components',va),('development_summaries',de)]:df.to_csv(O/f'{name}.csv',index=False)
def summarize(df,key):
 v=df.groupby([key,'test'],as_index=False).agg(populations=('seed','count'),detections=('detected','sum'),median_LOD=('LOD','median'),condition_detections=('condition_detected','sum'));v['rate']=v.detections/v.populations;v[['Wilson_low','Wilson_high']]=np.array([wilson(k,n) for k,n in zip(v.detections,v.populations)]);return v
bs=summarize(bg,'scale');ns=summarize(no,'noise');bs.to_csv(O/'background_summary.csv',index=False);ns.to_csv(O/'noise_summary.csv',index=False)
ms=mo.groupby('noise',as_index=False).mean(numeric_only=True);ms.to_csv(O/'mean_noise_predictions.csv',index=False)
# Paired architecture-condition contrasts, treating each population as one unit.
paired=[];rng=np.random.default_rng(2028189000);boot=rng.integers(0,20,(10000,20))
for s in scales:
 v=bg[bg.scale==s].pivot(index='seed',columns='test',values='detected')
 for t in ['joint','residual']:
  delta=(v[t]-v.green).to_numpy();lo,hi=np.quantile(delta[boot].mean(1),[.025,.975]);paired.append(dict(scale=s,test=t,mean_gain=delta.mean(),descriptive_bootstrap_low=lo,descriptive_bootstrap_high=hi,wins=int((delta>0).sum()),losses=int((delta<0).sum())))
pd.DataFrame(paired).to_csv(O/'paired_advantage.csv',index=False)
# Numeric audit. Expected moments are identities; agreement of MC averages is statistical, not asserted exact.
for f,h in p['source_hashes'].items():assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==h
maxerr=max(v for q in errors for stage in ['background','noise'] for k,v in q[stage].items() if 'error' in k)
assert maxerr<1e-6
positive=mo[mo.noise>0];rel=(positive.observed_mean_SSE-positive.predicted_SSE)/positive.predicted_SSE
comparison=dict(populations=20,conditions_per_population=4,developments=20000,source_hashes_verified=True,parameter_matching_verified=True,max_direct_LOD_error=maxerr,noise_draws_per_clean_population=200,median_absolute_relative_SSE_prediction_error=float(abs(rel).median()),max_absolute_relative_SSE_prediction_error=float(abs(rel).max()),conditional_moment_scope='Exact expectations over new independent Gaussian error, conditional on clean outcomes; plugin meanLOD/R2 approximations explicitly separate.')
dump('audit.json',comparison)
print(bs.to_string(index=False));print(ns[ns.test=='residual'].to_string(index=False));print(json.dumps(comparison,indent=2))
