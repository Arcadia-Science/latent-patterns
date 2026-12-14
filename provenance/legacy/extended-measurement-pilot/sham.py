from pathlib import Path
import numpy as np
O=Path('outputs/extended-measurement-pilot');z=np.load('work/extended-measurement-pilot/continuations.npz');A=z['fields'];mask=z['mask'];c=np.load('work/extended-measurement-pilot/limited_fields.npz');C=c['fields'];w=c['weights'];gains=c['gains'];n=len(A);counts=mask.reshape(10,4,10,4).sum((1,3));valid=counts>0;S=np.empty_like(C[:,0]);rng=np.random.default_rng(220713)
for t in range(A.shape[2]):
 for chem in range(2):
  vals=A[:,0,t,chem]*gains[:,chem,None]+rng.normal(size=(n,A.shape[-1]))*.01*A[:,0,0,chem].mean(1)[:,None]
  image=np.zeros((n,40,40));image[:,mask]=np.maximum(vals,0);sums=image.reshape(n,10,4,10,4).sum((2,4));S[:,t,chem]=sums[:,valid]/counts[valid]
mean=lambda v:np.sum(v*w,axis=-1)
rms=lambda v:np.sqrt(np.sum(np.mean(v*v,axis=-2)*w,axis=-1))
sham=np.c_[-(mean(S[:,2,1])-mean(C[:,0,2,1]))/.05,mean(S[:,5,0])-mean(C[:,0,5,0]),rms(S[:,5]-C[:,0,5]),rms(S[:,6]-C[:,0,6])]
z=np.load(O/'measurements.npz');out={k:z[k] for k in z.files};assert 'sham_limited' not in out
out['sham_limited']=sham;out['sham_ideal']=np.zeros_like(sham)
# Sham controls are used for matched predictive comparisons, not new marginal scans.
np.savez_compressed(O/'measurements.npz',**out)
