"""Compile a fresh solver and check one saved organism and the full 50-output panel."""
from pathlib import Path
import sys,shutil,json
import numpy as np
R=Path(__file__).resolve().parents[1];D=R/'build/simulator_smoke';D.mkdir(parents=True,exist_ok=True)
for p in (R/'simulator').glob('*'):
 if p.suffix in ('.py','.c'):shutil.copy2(p,D/p.name)
sys.path.insert(0,str(D))
import simulate_population as sim
from measurement_benchmark import observe
from panel import extended,TIMES,NEW_NAMES
z=np.load(R/'data/raw/extended-panel-validation/populations/population_01.npz');seed=int(z['seed']);g=sim.genome(1000,seed);p,e=sim.parameters(g,seed)
assert np.array_equal(g,z['genotypes']);np.testing.assert_array_equal(p,z['parameters'])
mask,nbr=sim.geometry(40);assert mask.sum()==1020;fn=sim.build_solver();ages=np.arange(0.,121.,5.)
f=sim.run_one(fn,p[0],mask,nbr,ages,seed,0);u=f[:,0][:,mask].astype(float);history=(u.std(1)/u.mean(1))[None]
base,_=observe(f[None,[0,4,23,24]],mask,e[:1],history,seed)
# The original noise streams depend on population size, so validate deterministic readouts here.
np.testing.assert_allclose(base[0,2:7],z['baseline'][0,2:7],rtol=1e-7,atol=1e-7)
initial=np.ascontiguousarray(f[-1][:,mask],dtype=float);A=np.empty((1,2,len(TIMES),2,int(mask.sum())))
for branch in range(2):
 ini=initial.copy();ini[1]+=branch*.05*initial[1].mean();assert fn(int(mask.sum()),nbr,p[0],ini,len(TIMES),TIMES,.05,A[0,branch])==0
ex=extended(A,p[:1],mask,1,2)['ideal'];out=np.c_[base,ex];assert out.shape==(1,50) and np.isfinite(out).all()
np.testing.assert_allclose(ex[0],z['ideal'][0],rtol=1e-6,atol=1e-7)
(D/'validation.json').write_text(json.dumps(dict(sites=int(mask.sum()),measurements=50,seed=seed,genome_and_parameters_match=True,deterministic_baseline_match=True,ideal_extensions_match=True),indent=2))
print('Fresh compiled simulation and full 50-measurement smoke check passed.')
