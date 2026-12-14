import sys,json
import numpy as np
sys.path.insert(0,'outputs/imperfect-knowledge/code')
import experiment as X
G=X.T.genome(128,X.SEED);fn=X.build_assumed_solver();i=29;rows=[]
for dose in [0,1,2]:
 g=G.copy();g[:,449]=dose;P,E=X.assumed_parameters(g,X.SEED,'interaction','diffusion_ratio_high');p=np.r_[P[i],0.];u=(p[0]+p[1])/p[3];v=p[1]/(p[2]*u*u)
 rng=np.random.default_rng(np.random.SeedSequence([X.SEED,2,i,0]));initial=np.array([u,v])[:,None]*(1+rng.uniform(-.02,.02,(2,X.T.NC)))
 arrays=[];statuses=[]
 for step in [1.,.5,.25]:
  a=np.empty((len(X.DENSE_TIMES),2,X.T.NC));status=fn(X.T.NC,X.T.NBR,p,initial,len(X.DENSE_TIMES),X.DENSE_TIMES,step,a);arrays.append(a);statuses.append(status)
 assert statuses[1:]==[0,0]
 cv=[a[-1,0].std()/a[-1,0].mean() for a in arrays[1:]]
 rows.append(dict(individual_index=i,dosage=dose,statuses=statuses,contrast_half=cv[0],contrast_quarter=cv[1],relative_contrast_difference=abs(cv[0]-cv[1])/cv[1],relative_field_RMS=float(np.sqrt(np.mean((arrays[1][-1]-arrays[2][-1])**2))/np.sqrt(np.mean(arrays[2][-1]**2)))))
(X.OUT/'retry_numerical_check.json').write_text(json.dumps(rows,indent=2));print(rows)
