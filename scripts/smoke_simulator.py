"""Compile a fresh solver and check one seeded organism and the full 50-output panel."""
from pathlib import Path
import sys,shutil,json,csv,os
import numpy as np
R=Path(__file__).resolve().parents[1];D=R/'build/simulator_smoke';D.mkdir(parents=True,exist_ok=True)
for p in (R/'simulator').glob('*'):
 if p.suffix in ('.py','.c'):shutil.copy2(p,D/p.name)
sys.path.insert(0,str(D))
import simulate_population as sim
from measurement_benchmark import observe
from panel import extended,TIMES,NAMES
config=json.loads((R/'configs/development_population_01.json').read_text())
seed=config['seed'];g=sim.genome(config['individuals'],seed);p,e=sim.parameters(g,seed)
mask,nbr=sim.geometry(40);assert mask.sum()==1020;fn=sim.build_solver();ages=np.arange(0.,121.,5.)
f=sim.run_one(fn,p[0],mask,nbr,ages,seed,0);u=f[:,0][:,mask].astype(float);history=(u.std(1)/u.mean(1))[None]
base,_=observe(f[None,[0,4,23,24]],mask,e[:1],history,seed)
initial=np.ascontiguousarray(f[-1][:,mask],dtype=float);A=np.empty((1,2,len(TIMES),2,int(mask.sum())))
for branch in range(2):
 ini=initial.copy();ini[1]+=branch*.05*initial[1].mean();assert fn(int(mask.sum()),nbr,p[0],ini,len(TIMES),TIMES,.05,A[0,branch])==0
ex=extended(A,p[:1],mask,1,2)['ideal'];out=np.c_[base,ex];assert out.shape==(1,50) and np.isfinite(out).all()
with (D/'measurements.csv').open('w',newline='') as handle:
 writer=csv.writer(handle);writer.writerow(['individual','seed',*NAMES]);writer.writerow([0,seed,*out[0]])
os.environ.setdefault('MPLCONFIGDIR',str(D/'mpl'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,axes=plt.subplots(1,4,figsize=(8,2.4),layout='constrained')
for ax,t in zip(axes,[0,40,80,120]):
 image=ax.imshow(f[t//5,0],vmin=np.nanmin(f[:,0]),vmax=np.nanmax(f[:,0]))
 ax.set_title(f't = {t}');ax.axis('off')
fig.colorbar(image,ax=axes,label='U concentration')
fig.savefig(D/'development.png',dpi=150)
plt.close(fig)
print(f'Illustrative seeded individual: {D}/measurements.csv and development.png')
