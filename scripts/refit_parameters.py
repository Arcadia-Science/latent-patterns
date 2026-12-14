"""Refit only the manuscript's phenotype-only nested parameter prediction model."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
import importlib.util,csv,json
import numpy as np
R=Path(__file__).resolve().parents[1];B=R/'build/parameter_refit';B.mkdir(parents=True,exist_ok=True)
spec=importlib.util.spec_from_file_location('coarse',R/'analyses/coarse_graining/run.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
fields=[];parameters=[];groups=[]
for pop in range(1,21):
 raw=R/'data/raw/extended-panel-validation/populations'
 with np.load(raw/f'population_{pop:02}.npz') as z,np.load(raw/f'endpoint_fields_{pop:02}.npz') as f,np.load(raw/f'mapping_{pop:02}_n250.npz') as q:
  ix=q['selected_indices'];assert len(ix)==250;fields.append(f['fields'][ix].astype(float));parameters.append(z['parameters'][ix]);groups.extend([pop]*250)
  if pop==1:mask=f['mask'].copy()
  else:assert np.array_equal(mask,f['mask'])
F=np.concatenate(fields);y=np.log(np.concatenate(parameters));g=np.array(groups);rows=[];alpha=[]
for w in m.WIDTHS:
 x=m.descriptors(F,mask,w);pred,chosen=m.outer_predictions(x,y,g);rows.extend(m.metrics(y,pred,g,w,'phenotype'))
 alpha.extend(dict(width=w,population=p,alpha=a) for p,a in chosen)
 np.savez_compressed(B/f'predictions_w{w}.npz',predicted_log_parameters=pred,true_log_parameters=y,population=g)
 print('Refitted width',w,flush=True)
m.write_csv(B/'parameter_recovery.csv',rows);m.write_csv(B/'selected_alpha.csv',alpha)
with open(R/'evidence/coarse-graining/parameter_recovery.csv') as f:old=list(csv.DictReader(f))
errors=[]
for r in rows:
 o=next(o for o in old if o['model']=='phenotype' and int(o['width'])==r['width'] and o['parameter']==r['parameter']);errors.append(abs(float(o['r2'])-r['r2']))
assert max(errors)<1e-8,max(errors)
(B/'validation.json').write_text(json.dumps(dict(max_r2_difference=max(errors),populations=20,organisms=5000),indent=2))
print('All phenotype-only R² values match frozen evidence.')
