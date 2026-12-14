import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
from pathlib import Path
import numpy as np,pandas as pd,json
O=Path('outputs/extended-measurement-pilot');z=np.load('work/extended-measurement-pilot/continuations.npz');A=z['fields'];P=z['parameters'];G=z['genotypes'];T=z['times'];delta=z['delta'];mask=z['mask'];n=len(A)
B=np.load('outputs/turing-qtl/measurement-study/baseline/analysis.npz');base=B['measurements'];bn=B['traits'].tolist()
names=['joint_U2V','joint_covUV','joint_covU2V','dynamic_U_slope','dynamic_V_slope','dynamic_field_change1','activity_mean','activity_cv','activity_lag_change1','pulse_V_depletion05','pulse_U_response1','pulse_field_response1','pulse_field_response5']
families=['joint']*3+['dynamics']*3+['activity']*3+['pulse']*4
controls=['control_V_depletion05','control_U_change1','control_field_change1','control_field_change5'];derived=['k_balance','k_dynamic','k_pulse'];rng=np.random.default_rng(492107)
# Same underlying noise draws define one predeclared practical assay scenario.
gains=np.exp(rng.normal(-.01**2/2,.01,(n,2)))
weights=np.ones(A.shape[-1])/A.shape[-1]
counts=mask.reshape(10,4,10,4).sum((1,3));valid=counts>0;cw=counts[valid]/counts.sum()
C=np.empty((*A.shape[:-1],valid.sum()))
for branch in range(2):
 for ti in range(len(T)):
  for chem in range(2):
   vals=A[:,branch,ti,chem]*gains[:,chem,None]+rng.normal(size=(n,A.shape[-1]))*.01*A[:,0,0,chem].mean(1)[:,None]
   image=np.zeros((n,40,40));image[:,mask]=np.maximum(vals,0);sums=image.reshape(n,10,4,10,4).sum((2,4))
   C[:,branch,ti,chem]=sums[:,valid]/counts[valid]
np.savez_compressed('work/extended-measurement-pilot/limited_fields.npz',fields=C,gains=gains,weights=cw)
# Latent activity readout; sensor targets reaction events, not the parameter itself.
rates=P[:,2,None,None]*A[:,0,:,0]**2*A[:,0,:,1]
reporter_gain=np.exp(rng.normal(-.01**2/2,.01,(n,1,1)))
noisy_reporter=np.clip(reporter_gain*rates/(1+rates)+rng.normal(0,.02,rates.shape),0,1)
def observe(F,w,activity,aw):
 mean=lambda x:np.sum(x*w,axis=-1)
 rms=lambda x:np.sqrt(np.sum(np.mean(x*x,axis=-2)*w,axis=-1))
 u=F[:,0,0,0];v=F[:,0,0,1];mu=mean(u);mv=mean(v);moment=mean(u*u*v)
 cov=mean(u*v)-mu*mv;cov2=moment-mean(u*u)*mv
 du=(mean(F[:,0,2,0])-mu)/.05;dv=(mean(F[:,0,2,1])-mv)/.05
 actmean=np.sum(activity*aw,axis=-1);actvar=np.sum((activity[:,0]-actmean[:,0,None])**2*aw,axis=-1)
 lag=actmean[:,0].copy()
 for ti in range(1,6):
  decay=np.exp(-(T[ti]-T[ti-1])/.5);lag=decay*lag+(1-decay)*.5*(actmean[:,ti]+actmean[:,ti-1])
 dep=(delta-(mean(F[:,1,2,1])-mean(F[:,0,2,1])))/.05
 # Delivered pulse is known; initial U2 measured before intervention.
 new=np.c_[moment,cov,cov2,du,dv,rms(F[:,0,5]-F[:,0,0]),actmean[:,0],np.sqrt(actvar)/actmean[:,0],lag-actmean[:,0],dep,mean(F[:,1,5,0])-mean(F[:,0,5,0]),rms(F[:,1,5]-F[:,0,5]),rms(F[:,1,6]-F[:,0,6])]
 ctr=np.c_[-dv,mean(F[:,0,5,0])-mu,rms(F[:,0,5]-F[:,0,0]),rms(F[:,0,6]-F[:,0,0])]
 # Existing panel supplies a calibrated b, so it stays exact in both scenarios.
 der=np.c_[P[:,1]/moment,(P[:,1]-dv)/moment,dep/(delta*mean(u*u))]
 return new,ctr,der
ideal,ci,di=observe(A,weights,rates,weights);limited,cl,dl=observe(C,cw,noisy_reporter,weights)
assay=P[:,2];assay_limited=assay*np.exp(rng.normal(-.05**2/2,.05,n))
allnames=bn+['ideal_'+s for s in names+controls+derived+['standardized_assay']]+['limited_'+s for s in names+controls+derived+['standardized_assay']]
Y=np.c_[base,ideal,ci,di,assay,limited,cl,dl,assay_limited]
assert np.isfinite(Y).all()
np.savez_compressed(O/'measurements.npz',measurements=Y,names=np.array(allnames),genotypes=G,parameters=P,baseline=base,ideal=ideal,limited=limited,control_ideal=ci,control_limited=cl,derived_ideal=di,derived_limited=dl,assay=assay,assay_limited=assay_limited,new_names=np.array(names),families=np.array(families))
pd.DataFrame(Y,columns=allnames).assign(individual_id=[f'F2_{i+1:04}' for i in range(n)]).to_csv(O/'measurements.csv',index=False)
rows=[]
for scenario,new,der in [('ideal',ideal,di),('limited',limited,dl)]:
 for j,name in enumerate(derived):
  err=(der[:,j]-P[:,2])/P[:,2];rows.append(dict(scenario=scenario,estimator=name,median_absolute_relative_error=np.median(abs(err)),p90_absolute_relative_error=np.quantile(abs(err),.9),correlation=np.corrcoef(der[:,j],P[:,2])[0,1]))
pd.DataFrame(rows).to_csv(O/'parameter_accuracy.csv',index=False)
# Instantaneous algebra is a validation only, not an assay or mapping phenotype.
r=P[:,2,None]*A[:,0,0,0]**2*A[:,0,0,1];dV=P[:,1]-r.mean(1);moment=(A[:,0,0,0]**2*A[:,0,0,1]).mean(1)
assert np.max(abs((P[:,1]-dV)/moment-P[:,2]))<1e-12
assert np.max(abs(r.mean(1)-P[:,1]+dV))<1e-12
assert np.max(abs((A[:,1,0,1]-A[:,0,0,1])-delta[:,None]))<1e-12
(O/'measurement_validation.json').write_text(json.dumps(dict(finite=True,original_panel_unchanged=bool(np.array_equal(Y[:,:37],base)),n_new_raw=len(names),instantaneous_balance_max_error=float(np.max(abs((P[:,1]-dV)/moment-P[:,2]))),ideal_reporter_mean_flux_cv_across_organisms=float(ideal[:,6].std()/ideal[:,6].mean())),indent=2))
print(pd.DataFrame(rows).to_string(index=False),flush=True)
# Curves characterize assay timing without using genotype to select the main interval.
curves=[]
for j,t in enumerate(T[1:],1):
 est=(delta-(A[:,1,j,1].mean(1)-A[:,0,j,1].mean(1)))/(t*delta*(A[:,0,0,0]**2).mean(1))
 err=abs(est/P[:,2]-1);curves.append(dict(interval=t,median_relative_error=np.median(err),p90_relative_error=np.quantile(err,.9)))
pd.DataFrame(curves).to_csv(O/'pulse_interval_sensitivity.csv',index=False)
