import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import sys,json,joblib,time
import numpy as np,pandas as pd
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
R=Path('outputs/measurement-panel-v1.0.0');O=Path('outputs/extended-panel-validation');sys.path.insert(0,str(R/'code'))
from panel import panels,extended
# Golden dataset reproduces every new observation, control and benchmark.
a=np.load('work/extended-measurement-pilot/continuations.npz');gold=np.load('outputs/extended-measurement-pilot/measurements.npz');e=extended(a['fields'],a['parameters'],a['mask'],492107,220713)
errors={k:float(np.max(abs(v-gold[k]))) for k,v in e.items()};assert max(errors.values())<1e-12
(O/'golden_validation.json').write_text(json.dumps(errors,indent=2));del a,e
P=panels(gold);G=gold['genotypes'];scores=pd.read_csv('outputs/extended-measurement-pilot/prediction_scores.csv');models={};choices=[];start=time.time()
for l,m in zip(['a','b','Du','Dv','k','mu'],[29,239,449,659,834,964]):
 for kind in ['linear','trees']:
  for p,X in P.items():
   choices0=scores[(scores.locus==l)&(scores.model==kind)&(scores.panel==p)].setting;assert len(choices0)==5
   setting=float(choices0.mode().min())
   if kind=='linear':model=make_pipeline(StandardScaler(),LogisticRegression(C=setting,max_iter=2000,tol=1e-5))
   else:model=HistGradientBoostingClassifier(max_leaf_nodes=int(setting),max_iter=90,learning_rate=.08,l2_regularization=2,min_samples_leaf=25,early_stopping=False,random_state=51)
   model.fit(X,G[:,m]);models[l,kind,p]=model
   it=int(model[-1].n_iter_[0]) if kind=='linear' else 0;assert it<2000
   choices.append(dict(locus=l,model=kind,panel=p,setting=setting,iterations=it))
 print('Trained',l,round(time.time()-start),flush=True)
priors={l:np.bincount(G[:,m],minlength=3)/len(G) for l,m in zip(['a','b','Du','Dv','k','mu'],[29,239,449,659,834,964])}
joblib.dump(dict(models=models,priors=priors),O/'locked_pilot_models.joblib',compress=3)
pd.DataFrame(choices).to_csv(O/'locked_model_settings.csv',index=False)
