"""Conditional global-null check with independent genomes and locked panels."""
import numpy as np
import pandas as pd
import study as S
A=S.architectures()[0];z=np.load(S.OUT/'populations'/f"{A['name']}_01.npz");Y=z['measurements'][:,:125];spec=S.panel_specs(A['name']);rows=[]
for rep in range(1,21):
 seed=2028101800+rep;dest=S.OUT/'populations'/f'null_{rep:02}.npz'
 if not dest.exists():
  lod,null,ranks,error=S.mapping(S.T.genome(125,seed),Y,spec,seed);np.savez_compressed(dest,lod=lod,null_maxima=null,OLS_error=error)
 q=np.load(dest)
 for k,b in enumerate(S.BUDGETS):
  ix=[i for i,x in enumerate(spec) if x['budget']==b];observed=q['lod'][:,ix].max();p=(1+(q['null_maxima'][:,k]>=observed).sum())/1000
  rows.append(dict(replicate=rep,budget=b,p=p,false_positive=p<=.05))
 print('NULL',rep,flush=True)
pd.DataFrame(rows).to_csv(S.OUT/'null_audit.csv',index=False)
