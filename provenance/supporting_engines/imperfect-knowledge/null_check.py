"""Primary-size global-null calibration audit, independent of assay selection."""
import time
import numpy as np
import pandas as pd
import experiment as E
Y=np.load(E.OUT/'populations/reference_01.npz')['measurements'][:,:125]
rows=[];start=time.time()
for rep in range(1,21):
 seed=2028101400+rep;dest=E.OUT/'populations'/f'null_n125_{rep:02}.npz'
 if not dest.exists():
  G=E.T.genome(125,seed);lod,null,usable,error=E.T.mapping(G,Y,seed)
  p=(1+(null>=lod.max()).sum())/1000
  np.savez_compressed(dest,p=p,max_LOD=lod.max(),null_maxima=null,OLS_error=error)
 z=np.load(dest);rows.append(dict(replicate=rep,seed=seed,p=float(z['p']),false_positive=float(z['p'])<=.05))
 print('NULL',rep,round(time.time()-start,1),flush=True)
pd.DataFrame(rows).to_csv(E.OUT/'global_null_check.csv',index=False)
print('False-positive populations:',sum(r['false_positive'] for r in rows),'/20',flush=True)
