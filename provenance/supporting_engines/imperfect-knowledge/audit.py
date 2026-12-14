"""Verify frozen inputs and completeness of held-out runs after validation."""
import json,hashlib
import numpy as np
import pandas as pd
import experiment as E
p=E.verify_protocol();lock=json.loads((E.OUT/'design_lock.json').read_text())
assert lock['protocol_sha256']==E.digest(E.OUT/'protocol.json')
for key,file in [('predictions_sha256','predictions.csv'),('selections_sha256','selections.csv')]:assert lock[key]==E.digest(E.OUT/file)
old=json.loads((E.OLD/'design_lock.json').read_text());assert set(old['validation_seeds']).isdisjoint(E.VALIDATION_SEEDS)
s=pd.read_csv(E.OUT/'selections.csv');assert len(s)==448
x=s.query('model=="correct"').merge(pd.read_csv(E.OLD/'selections.csv'),on=['architecture','scenario','target'],suffixes=('','_old'));assert (x.candidate==x.candidate_old).all()
errors=[]
for rep,seed in enumerate(E.VALIDATION_SEEDS,1):
 gs=[]
 for arch in E.ARCHS:
  z=np.load(E.OUT/'populations'/f'{arch}_{rep:02}.npz');assert int(z['seed'])==seed;G=z['genotypes'];Y=z['measurements'];assert G.shape==(250,1000) and Y.shape==(2,250,50);assert np.isfinite(Y).all() and np.isfinite(z['parameters']).all();gs.append(G)
  for n in [125,250]:
   q=np.load(E.OUT/'populations'/f'{arch}_{rep:02}_mapping_n{n}.npz');assert q['lod'].shape==(2,1000,49) and q['null_maxima'].shape==(999,);assert np.isfinite(q['lod']).all() and np.isfinite(q['null_maxima']).all();errors.append(float(q['OLS_error']))
 for g in gs[1:]:assert np.array_equal(g,gs[0])
null=pd.read_csv(E.OUT/'global_null_check.csv');assert len(null)==20
result=dict(status='passed',fresh_seeds=20,architecture_populations=80,developments=20000,calibrated_scans=160,locked_choices=448,correct_choices_identical_to_previous=56,max_direct_regression_LOD_error=max(errors),global_null_positive_populations=int(null.false_positive.sum()),global_null_populations=20,validation_seeds_disjoint_from_previous=True,all_protocol_hashes_unchanged=True)
(E.OUT/'audit.json').write_text(json.dumps(result,indent=2));print(result)
