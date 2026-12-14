import sys,json
from pathlib import Path
import numpy as np
sys.path.insert(0,'outputs/turing-qtl')
from simulate_population import build_solver,geometry
O=Path('outputs/extended-measurement-pilot');z=np.load('work/extended-measurement-pilot/continuations.npz');A=z['fields'];P=z['parameters'];T=z['times'];delta=z['delta'];mask,nbr=geometry(40);fn=build_solver();errors=[]
for i in np.linspace(0,999,40,dtype=int):
 fine=np.empty_like(A[i])
 for b in range(2):
  assert fn(int(mask.sum()),nbr,np.ascontiguousarray(P[i]),np.ascontiguousarray(A[i,b,0]),len(T),T,.025,fine[b])==0
 def pulse(F):return (delta[i]-(F[1,2,1].mean()-F[0,2,1].mean()))/(.05*delta[i]*np.mean(F[0,0,0]**2))
 errors.append(abs(pulse(fine)-pulse(A[i]))/P[i,2])
r=json.loads((O/'solver_validation.json').read_text());r['halfstep_pulse_k_max_relative_difference']=float(max(errors));r['halfstep_pulse_k_median_relative_difference']=float(np.median(errors));assert max(errors)<.005
(O/'solver_validation.json').write_text(json.dumps(r,indent=2));print(r)
