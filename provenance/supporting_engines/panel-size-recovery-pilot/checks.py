"""Small independent reference checks for the nested mapping engine.
Uses a DIFFERENT architecture/population from the plotted pilot. No results here
enter the scientific recovery curve. Includes a constant-first ordering.
"""
import panel_curve as M
import numpy as np
from pathlib import Path
z=np.load(M.ROOT/'outputs/bayesian-panel-design-v1/validation/dense_pleiotropy_1_0.npz')
G=z['genotypes'][:125];Y=z['measurements'][1,:125]
orders=np.array([[19,*[j for j in range(50) if j!=19]],list(range(49,-1,-1)),np.random.default_rng(811).permutation(50)])
sizes=[1,2,6,25,50];out=M.ROOT/'work/panel-size-recovery-pilot/reference-check';out.mkdir(parents=True,exist_ok=True)
lod,null,ranks,checks=M.mapping(G,Y,orders,sizes,19,812,out)
assert ranks[0,0]==0 and np.array_equal(lod[:,0,0],np.zeros(len(G.T))) and np.array_equal(null[:,0,0],np.zeros(19))
# Reference every genomic marker for the first permutation, using direct
# residual covariance determinants, not the nested-score C implementation.
perm=np.random.default_rng(812).permutation(len(G));err=0
for c,k in [(0,2),(1,4),(2,0)]:
 x=Y[perm][:,orders[c,:sizes[k]]];x=x-x.mean(0);sd=x.std(0);x[:,sd<1e-10]=0;sd[sd<1e-10]=1;x/=sd
 u,s,_=np.linalg.svd(x,full_matrices=False);r=0 if s[0]<1e-10 else int(np.sum(s>s[0]*1e-8));u=u[:,:r];values=[]
 for m in range(G.shape[1]):
  D=np.c_[np.ones(len(G)),G[:,m].astype(float)-1,G[:,m]==1];e=u-D@np.linalg.lstsq(D,u,rcond=None)[0]
  values.append(0 if r==0 else -.5*len(G)*np.linalg.slogdet(e.T@e)[1]/np.log(10))
 err=max(err,abs(max(values)-null[0,c,k]))
assert err<1e-7,err
checks.update(all_marker_first_permutation_maximum_error=err,constant_only_panel='LOD0 and null0 confirmed',second_population='dense_pleiotropy_1_0, first125 organisms; software test only',status='passed')
M.dump(Path(__file__).resolve().parents[1]/'software_checks.json',checks)
print(checks)
