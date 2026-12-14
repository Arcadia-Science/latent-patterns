"""Verify the completed extension and record numerical/provenance checks."""
from pathlib import Path
import json,hashlib
import numpy as np
O=Path(__file__).resolve().parents[1]
def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 cfg=read(O/'protocol.json');assert read(O/'extraction_status.json')['complete']
 for p,h in cfg['source_hashes'].items():assert digest(p)==h,p
 root=O.parents[1];cases=[];errors={};rank=[];all_seconds=[];spans=[]
 for a in cfg['architectures']:
  for r in [0,1]:
   name=f'{a["name"]}_{r}';folder=O/'populations'/name
   assert digest(root/'outputs/bayesian-panel-design-v1/validation'/f'{name}.npz')==cfg['population_hashes'][name]
   done=read(folder/'complete.json');all_seconds.append(done['seconds']);end=(folder/'complete.json').stat().st_mtime;spans.append((end-done['seconds'],end))
   for stage,shape in [('curve',(6,200,18)),('pairs',(6,1275)),('removals',(6,7651))]:
    z=np.load(folder/f'{stage}.npz');assert z['causal_lod'].shape==shape
    assert z['null_maxima'].shape==(999,)+shape[1:]
    for k in ['causal_lod','null_maxima','ranks']:assert np.isfinite(z[k]).all(),(name,stage,k)
    assert np.min(z['causal_lod'])>=-1e-8
    assert np.min(z['ranks'])>=0 and np.max(z['ranks'])<=50
    checks=read(folder/f'{stage}.checks.json')
    if 'reused_pilot' in checks:assert digest(checks['reused_pilot'])==checks['source_sha256']
    for k,v in checks.items():
     if 'error' in k:errors[k]=max(errors.get(k,0),v);assert v<1e-6,(name,stage,k,v)
     if k.endswith('agree'):assert v is True,(name,stage,k)
   d=np.load(folder/'decisions.npz');curve=d['curve'];assert (curve[:,:,-1]==d['full'][:,None]).all()
   orders=np.load(root/'outputs/panel-size-recovery-pilot/orderings.npy')
   cz=np.load(folder/'curve.npz');pz=np.load(folder/'pairs.npz')
   singleton_error=float(np.max(abs(cz['causal_lod'][:,:,0]-pz['causal_lod'][:,orders[:,0]])))
   singleton_null_error=float(np.max(abs(cz['null_maxima'][:,:,0]-pz['null_maxima'][:,orders[:,0]])))
   assert singleton_error<1e-6 and singleton_null_error<1e-6
   errors['curve_singleton_LOD_error']=max(errors.get('curve_singleton_LOD_error',0),singleton_error)
   errors['curve_singleton_null_error']=max(errors.get('curve_singleton_null_error',0),singleton_null_error)
   assert not (d['robust_joint'] & ~d['joint']).any()
   assert (d['curve'][:,:,0]==d['single'][:,orders[:,0]]).all()
   # The frozen matched-deletion registry puts the full panel last and removes
   # its members in ascending assay order. This verifies interpretation of U.
   registry=read(root/'outputs/assay-complementarity-pilot/panels.json')
   full_index=len(registry['parents'])-1
   assert [j for p,j in registry['children'] if p==full_index]==list(range(50))
   assert not d['single'][:,19].any(),(name,'constant 1x1 contrast significant')
   rank.append(int(np.load(folder/'curve.npz')['ranks'][0,-1]));cases.append(name)
 result={'complete_populations':len(cases),'new_population_analyses':23,'reused_pilot':1,'architectures':12,'source_and_population_hashes_verified':True,'reporting_code_sha256':{v.name:digest(v) for v in (O/'code').glob('*.py')},'all_arrays_finite_and_expected_shapes':True,'all_full_panel_decisions_agree':True,'constant_assay_never_detects':True,'full_ranks':sorted(set(rank)),'maximum_numerical_errors':errors,'sum_case_seconds_including_compression':sum(all_seconds),'wall_seconds_from_case_span':max(v[1] for v in spans)-min(v[0] for v in spans),'cases':cases}
 assert len(cases)==24
 (O/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
