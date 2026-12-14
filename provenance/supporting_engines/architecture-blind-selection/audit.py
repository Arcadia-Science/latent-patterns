"""Verify source locks, design/test lineage, genetic construction and completeness."""
import json
import numpy as np
import study as S
O=S.OUT;S.verify();blind=json.loads((O/'blind_lock.json').read_text());informed=json.loads((O/'informed_lock.json').read_text());meta=json.loads((O/'architectures.json').read_text())
assert blind['protocol_sha256']==S.digest(O/'protocol.json')
assert blind['scores_sha256']==S.digest(O/'blind_candidate_scores.csv')
assert meta['blind_lock_sha256']==S.digest(O/'blind_lock.json')==informed['blind_lock_sha256']
assert informed['architectures_sha256']==S.digest(O/'architectures.json')
for prior in S.WIDTHS:
 z=np.load(O/'design'/f'{prior}.npz');assert set(z.files)=={'latent','measurements','diagnostics'};assert z['latent'].shape==(1024,6) and z['measurements'].shape==(3,2,1024,50);assert np.isfinite(z['measurements']).all();assert S.digest(O/'design'/f'{prior}.npz')==blind['design_hashes'][f'{prior}.npz']
for name,h in informed['design_hashes'].items():assert S.digest(O/'informed'/name)==h
for a in meta['architectures']:
 B,D,C=map(np.array,[a['B'],a['D'],a['C']]);v=.5*(B*B).sum(0)+.25*(D*D).sum(0)+.25*(C*C).sum(0);assert np.allclose(v,np.array(a['genetic_log_sd'])**2,rtol=1e-12);assert len({m//100 for m in a['markers']})==6
for rep,seed in enumerate(S.VAL_SEEDS,1):
 expected=None
 for a in meta['architectures']:
  z=np.load(O/'populations'/f"{a['name']}_{rep:02}.npz");assert int(z['seed'])==seed
  if expected is None:expected=z['genotypes']
  else:assert np.array_equal(expected,z['genotypes'])
  for n in [125,250]:
   q=np.load(O/'populations'/f"{a['name']}_{rep:02}_mapping_n{n}.npz");assert q['lod'].shape==(1000,80) and q['null_maxima'].shape==(999,4);assert np.isfinite(q['lod']).all() and np.isfinite(q['null_maxima']).all();assert float(q['OLS_error'])<1e-6
old=json.loads((S.ROOT/'outputs/imperfect-knowledge/design_lock.json').read_text());assert set(S.VAL_SEEDS).isdisjoint(old['validation_seeds'])
print('All design and architecture locks, genetic variance checks, 80 paired developments batches, 160 scans, and fresh seeds passed.')
