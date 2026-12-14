"""Numerical checks. No output of these checks enters panel selection."""
import json,time
import numpy as np
import study as S
# Test the new arbitrary-panel scan against direct regression using earlier data.
z=np.load(S.ROOT/'outputs/imperfect-knowledge/populations/reference_01.npz');spec=[]
rng=np.random.default_rng(401)
for scenario in S.SCENARIOS:
 spec.append(dict(scenario=scenario,budget=0,method='baseline',indices=S.BASELINE))
 for b in [1,2,4]:
  for i in range(13):spec.append(dict(scenario=scenario,budget=b,method=str(i),indices=S.BASELINE+rng.choice(S.CAND,b,False).tolist()))
start=time.time();old=S.PERMS;S.PERMS=9
lod,null,ranks,error=S.mapping(z['genotypes'][:125],z['measurements'][:,:125],spec,891);S.PERMS=old
# Broad biological design: verify the K=0 original-law adapter at half step.
rng=np.random.default_rng(402);latent=rng.uniform(-.4,.4,(8,6));P,y,diag=S.measure(latent,892)
yhalf,_=S.I.simulated_measurements(P,P[:,:2]/S.BASE[:2],892,0.,step=.5)
u=S.NAMES.index('u_cv');relative_cv_rms=float(np.linalg.norm(y[0,:,u]-yhalf[0,:,u])/np.linalg.norm(yhalf[0,:,u]))
result=dict(mapping_direct_regression_max_error=error,mapping_seconds_9_permutations=time.time()-start,half_step_relative_contrast_RMS=relative_cv_rms,prior_design_diagnostics=diag)
S.dump(S.OUT/'numerical_checks.json',result);print(result)
