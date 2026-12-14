from pathlib import Path
import csv,subprocess,itertools,json,sys
import numpy as np
O=Path('outputs/panel-size-development-50');T=Path('/tmp/panel-development-smoketest');T.mkdir(exist_ok=True)
sizes=[100,250,500,1000];ages=np.arange(0,121,5);loci=['a','b','Du','Dv','k','mu'];D=[]
for n in sizes:
 z=np.load(O/'populations'/f'mapping_01_n{n}.npz');D.append(np.repeat((z['causal_adjusted_p']<=.05)[None],20,axis=0))
D=np.stack(D);np.savez(T/'recovery_arrays.npz',detected=D,sizes=sizes,times=ages)
with (T/'detection_long.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['n','population','time','measurement_id','locus','detected'])
 for si,n in enumerate(sizes):
  for pop in range(20):
   for ti,t in enumerate(ages):
    for mi in range(50):
     for li,l in enumerate(loci):w.writerow([n,pop+1,t,mi+1,l,int(D[si,pop,ti,mi,li])])
subprocess.run(['/usr/local/bin/Rscript',str(O/'code/optimize.R'),str(T)],check=True,stdout=subprocess.DEVNULL)
rows=list(csv.DictReader((T/'minimum_panels.csv').open()));num=0
for si,n in enumerate(sizes):
 for ti,t in enumerate(ages):
  X=D[si,0,ti];full=X.any(0).all();rr=[r for r in rows if int(r['n'])==n and r['window']==str(t)]
  if not full:assert all(r['status']=='infeasible_full_panel' for r in rr);num+=1;continue
  k=int(rr[0]['minimum']);assert all(int(r['minimum'])==k for r in rr)
  # Exhaustive integer bitmask search verifies smaller-cardinality infeasibility.
  masks=[sum(int(v)<<j for j,v in enumerate(row)) for row in X]
  for kk in range(1,k):
   for c in itertools.combinations(range(50),kk):
    m=0
    for j in c:m|=masks[j]
    assert m!=63,(n,t,k,c)
  for r in rr:
   ids=[int(x)-1 for x in r['selected_ids'].split(';')];assert X[ids].any(0).all()
  num+=1
(O/'optimizer_validation.json').write_text(json.dumps({'tests':num,'design':'Synthetic duplicate copies of first population used ONLY for software checks; not an inferential cohort. Exhaustive smaller subsets vs certified MILP optimum at all100 n-age cells.','passed':True},indent=2))
subprocess.run([sys.executable,str(O/'code/report.py'),str(T)],check=True)
