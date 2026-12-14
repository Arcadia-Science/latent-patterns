# Assumed-model observation adapter. The frozen true panel is NOT changed.
# Only reaction-event activity uses the assumed reaction law, rather than
# silently reporting the original law on incompatible simulated fields.
"""Frozen panel v1.0.0. Legacy 37 retained; 13 modality extensions.
Genotypes are never inputs to observation functions. P is used only to generate
synthetic reaction reporter activity and separately labeled assay benchmarks.
"""
import numpy as np
from measurement_benchmark import NAMES as BASE_NAMES
NEW_NAMES=['joint_U2V','joint_covUV','joint_covU2V','dynamic_U_slope','dynamic_V_slope','dynamic_field_change1','activity_mean','activity_cv','activity_lag_change1','pulse_V_depletion05','pulse_U_response1','pulse_field_response1','pulse_field_response5']
NAMES=BASE_NAMES+NEW_NAMES
TIMES=np.array([0.,.01,.05,.1,.5,1.,5.])
def extended(A,P,mask,seed,sham_seed,saturation=0.):
 n=len(A);T=TIMES;delta=.05*A[:,0,0,1].mean(1);rng=np.random.default_rng(seed)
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
 # Latent activity readout; sensor targets reaction events, not the parameter itself.
 rates=P[:,2,None,None]*A[:,0,:,0]**2*A[:,0,:,1]
 if saturation>0:rates *= (1+1/saturation)/(1+A[:,0,:,0]/saturation)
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
 S=np.empty_like(C[:,0]);rng=np.random.default_rng(sham_seed)
 for t in range(A.shape[2]):
  for chem in range(2):
   vals=A[:,0,t,chem]*gains[:,chem,None]+rng.normal(size=(n,A.shape[-1]))*.01*A[:,0,0,chem].mean(1)[:,None]
   image=np.zeros((n,40,40));image[:,mask]=np.maximum(vals,0);sums=image.reshape(n,10,4,10,4).sum((2,4));S[:,t,chem]=sums[:,valid]/counts[valid]
 mean=lambda v:np.sum(v*cw,axis=-1)
 rms=lambda v:np.sqrt(np.sum(np.mean(v*v,axis=-2)*cw,axis=-1))
 sham=np.c_[-(mean(S[:,2,1])-mean(C[:,0,2,1]))/.05,mean(S[:,5,0])-mean(C[:,0,5,0]),rms(S[:,5]-C[:,0,5]),rms(S[:,6]-C[:,0,6])]
 return dict(ideal=ideal,limited=limited,control_ideal=ci,control_limited=cl,derived_ideal=di,derived_limited=dl,assay=assay,assay_limited=assay_limited,sham_ideal=np.zeros_like(sham),sham_limited=sham)

def panels(z):
 base=z['baseline'];out={'baseline37':base}
 for scenario in ['ideal','limited']:
  a=z[scenario];ctr=z['control_'+scenario]
  for family,ix in [('joint',slice(0,3)),('dynamics',slice(3,6)),('activity',slice(6,9)),('pulse',slice(9,13))]:out[scenario+'_'+family]=np.c_[base,a[:,ix]]
  out[scenario+'_all_raw']=np.c_[base,a]
  out[scenario+'_controls']=np.c_[base,ctr]
  out[scenario+'_controls_pulse']=np.c_[base,ctr,a[:,9:13]]
  out[scenario+'_controls_sham']=np.c_[base,ctr,z['sham_'+scenario]]
  out[scenario+'_derived']=np.c_[base,z['derived_'+scenario]]
  out[scenario+'_assay']=np.c_[base,z['assay' if scenario=='ideal' else 'assay_limited']]
 return out
