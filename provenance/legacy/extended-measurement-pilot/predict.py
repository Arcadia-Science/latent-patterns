import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
from pathlib import Path
import numpy as np,pandas as pd,json,time,sys
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import log_loss
from threadpoolctl import threadpool_limits
O=Path('outputs/extended-measurement-pilot')
def make(kind,reg):
 if kind=='linear':return make_pipeline(StandardScaler(),LogisticRegression(C=reg,max_iter=2000,tol=1e-5))
 return HistGradientBoostingClassifier(max_leaf_nodes=reg,max_iter=90,learning_rate=.08,l2_regularization=2,min_samples_leaf=25,early_stopping=False,random_state=51)
def one(fold):
 threadpool_limits(1);z=np.load(O/'measurements.npz');base=z['baseline'];G=z['genotypes'];rng=np.random.default_rng(920103);f=np.empty(len(G),int);f[rng.permutation(len(G))]=np.arange(len(G))%5
 test=f==fold;val=f==(fold+1)%5;train=~(test|val);dev=~test
 panels={'baseline37':base}
 for scenario in ['ideal','limited']:
  a=z[scenario];ctr=z['control_'+scenario];der=z['derived_'+scenario]
  for family,ix in [('joint',slice(0,3)),('dynamics',slice(3,6)),('activity',slice(6,9)),('pulse',slice(9,13))]:panels[scenario+'_'+family]=np.c_[base,a[:,ix]]
  panels[scenario+'_all_raw']=np.c_[base,a];panels[scenario+'_controls']=np.c_[base,ctr];panels[scenario+'_controls_pulse']=np.c_[base,ctr,a[:,9:13]]
  panels[scenario+'_derived']=np.c_[base,der];panels[scenario+'_assay']=np.c_[base,z['assay' if scenario=='ideal' else 'assay_limited']]
  if 'sham_'+scenario in z.files:panels[scenario+'_controls_sham']=np.c_[base,ctr,z['sham_'+scenario]]
 shamonly='--sham' in sys.argv
 if shamonly:panels={k:v for k,v in panels.items() if k.endswith('_controls_sham')}
 suffix='_sham' if shamonly else ''
 rows=[];pred={};choices=[];iters=[];start=time.time()
 for locus,m in zip(['a','b','Du','Dv','k','mu'],[29,239,449,659,834,964]):
  y=G[:,m];prior=np.bincount(y[dev],minlength=3)/sum(dev);base_loss=log_loss(y[test],np.tile(prior,(sum(test),1)),labels=[0,1,2])
  for kind,regs in [('linear',[.01,1.]),('trees',[7,15])]:
   for panel,X in panels.items():
    losses=[]
    for r in regs:
     model=make(kind,r);model.fit(X[train],y[train]);losses.append(log_loss(y[val],model.predict_proba(X[val]),labels=[0,1,2]))
     if kind=='linear':iters.append(int(model[-1].n_iter_[0]))
    best=regs[np.argmin(losses)];model=make(kind,best);model.fit(X[dev],y[dev]);p=model.predict_proba(X[test]);loss=log_loss(y[test],p,labels=[0,1,2])
    if kind=='linear':iters.append(int(model[-1].n_iter_[0]))
    rows.append(dict(fold=fold,locus=locus,model=kind,panel=panel,bits=(base_loss-loss)/np.log(2),accuracy=np.mean(p.argmax(1)==y[test]),setting=best));pred[locus+'__'+kind+'__'+panel]=p
  print('Fold',fold,'locus',locus,'done',round(time.time()-start),flush=True)
 pd.DataFrame(rows).to_csv(O/f'prediction{suffix}_fold_{fold}.csv',index=False)
 np.savez_compressed(O/f'predictions{suffix}_fold_{fold}.npz',test_indices=np.flatnonzero(test),**pred)
 (O/f'prediction{suffix}_validation_{fold}.json').write_text(json.dumps(dict(max_iterations=max(iters),fits_at_cap=sum(v>=2000 for v in iters),fits=len(iters))))
 return fold
if __name__=='__main__':
 import multiprocessing as mp
 with mp.get_context('spawn').Pool(4,maxtasksperchild=1) as pool:print(pool.map(one,range(5)))
