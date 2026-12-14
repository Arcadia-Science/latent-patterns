"""Independent deletion-kernel tests on another population; excluded from results."""
from pathlib import Path
import numpy as np
import importlib.util
spec=importlib.util.spec_from_file_location('assay_engine',Path(__file__).with_name('run.py'))
R=importlib.util.module_from_spec(spec);spec.loader.exec_module(R)
z=np.load(R.ROOT/'outputs/bayesian-panel-design-v1/validation/dense_pleiotropy_1_0.npz');G=z['genotypes'][:125];Y=z['measurements'][1,:125]
parents=[[19],[2,7],[0,2,9],list(range(50))]
children=[(p,j) for p,ix in enumerate(parents) for j in ix]
lod,null,ranks,checks=R.mapping(G,Y,parents,children,918,19,'software-check')
assert ranks[0]==0 and ranks[4]==0 and np.all(lod[:,[0,4]]==0)
# mean_u and linear_u_reflectance are exactly linearly redundant in this model.
assert ranks[1]==1 and ranks[5]==1 and ranks[6]==1
assert np.max(abs(lod[:,1]-lod[:,5]))<1e-8 and np.max(abs(lod[:,1]-lod[:,6]))<1e-8
panels=parents+[[j for j in parents[p] if j!=removed] for p,removed in children]
order=np.random.default_rng(918).permutation(len(G));err=0
# Independently reconstruct every genomic-marker score for selected deletions.
for j in [4,5,7,len(panels)-1]:
 ix=panels[j];r=0
 if ix:
  x=Y[order][:,ix];x=x-x.mean(0);sd=x.std(0);x[:,sd<1e-10]=0;sd[sd<1e-10]=1;x/=sd
  u,s,_=np.linalg.svd(x,full_matrices=False);r=0 if s[0]<1e-10 else int(np.sum(s>s[0]*1e-8));u=u[:,:r]
 values=[]
 for marker in range(G.shape[1]):
  if r==0:values.append(0.);continue
  D=np.c_[np.ones(len(G)),G[:,marker].astype(float)-1,G[:,marker]==1];e=u-D@np.linalg.lstsq(D,u,rcond=None)[0]
  values.append(-.5*len(G)*np.linalg.slogdet(e.T@e)[1]/np.log(10))
 err=max(err,abs(max(values)-null[0,j]))
assert err<1e-7,err
checks.update(software_only_second_population='dense_pleiotropy_1_0, first125 organisms',constant_and_empty_panels='passed',redundant_assay_removal='passed',independent_genomewide_permutation_max_error=err,status='passed')
R.dump(Path(__file__).resolve().parents[1]/'software_checks.json',checks);print(checks)
