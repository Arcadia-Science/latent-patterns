"""Recompute manuscript statistics from frozen observations and calibrated scans.
No simulations or new permutation searches are launched by this entry point.
"""
from pathlib import Path
import csv,json,argparse,re,sys
import numpy as np
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R))
from workflows.benchmark_calibration import paper_scan
parser=argparse.ArgumentParser(description=__doc__);group=parser.add_mutually_exclusive_group();group.add_argument('--from-seed',dest='from_seed',action='store_true');group.add_argument('--archive',dest='from_seed',action='store_false');parser.set_defaults(from_seed=True);args=parser.parse_args()
FRESH=R/'build/from_seed';B=FRESH/'paper' if args.from_seed else R/'build';B.mkdir(parents=True,exist_ok=True)
def raw(path):
 if not args.from_seed:return R/'data/raw'/path
 if path.startswith('development/'):
  m=re.fullmatch(r'development/mapping_(\d+)_n(\d+)\.npz',path)
  if not m:raise ValueError(path)
  return FRESH/f'development_{int(m[1]):02}'/f'mapping_n{m[2]}.npz'
 if path.startswith('dv-complementarity-mechanism/'):return FRESH/'dv/fresh'
 if path.startswith('dv-masking-intervention/'):return FRESH/'dv/background'
 return FRESH/path
def evidence(path):
 if not args.from_seed:return R/'evidence'/path
 if path=='k-measurement-mechanism/mapping.csv':return FRESH/'coarse/mapping.csv'
 if path=='k-measurement-mechanism/coefficient_decomposition.csv':return FRESH/'coarse/coefficient_decomposition.csv'
 if path=='coarse-graining/parameter_recovery.csv':return FRESH/'coarse/parameter_recovery.csv'
 raise ValueError(path)

LOCI=['a','b','Du','Dv','k','mu'];MARKERS=[29,239,449,659,834,964];SIZES=[100,250,500,1000]
def read(p):
 with open(p) as f:return list(csv.DictReader(f))
def write(name,rows):
 rows=list(rows)
 with open(B/name,'w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def check(x,y):np.testing.assert_allclose(x,y,rtol=1e-9,atol=1e-9)
D=read(R/'definitions/categories.csv');NAMES=[r['measurement'] for r in D];assert len(NAMES)==50
# The publication family contains the 50 displayed assays (49 variable).
z=paper_scan(np.load(raw('benchmark/mapping.npz')),NAMES)
L=z['lod'][MARKERS].T
null=z['permutation_maxima'].max(1);P=np.ones_like(L)
for j in range(50):
 for k in range(6):
  if np.isfinite(L[j,k]):P[j,k]=(1+(null>=L[j,k]).sum())/(len(null)+1)
assert np.isfinite(L).sum()==294;assert (P<=.05).sum(0).tolist()==[32,24,40,37,7,11]
write('benchmark_mapping.csv',[dict(id=j+1,measurement=NAMES[j],locus=l,lod=L[j,k],adjusted_p=P[j,k],detected=int(P[j,k]<=.05)) for j in range(50) for k,l in enumerate(LOCI)])
y=read(raw('benchmark/extended50_ideal.csv'));cv=np.array([float(r['u_cv']) for r in y]);assert len(y)==1000
summary={'benchmark':dict(n=len(y),estimable_pairs=int(np.isfinite(L).sum()),calibration_columns=int(z['variable'].sum()),threshold=float(z['joint_threshold']),locus_counts=dict(zip(LOCI,(P<=.05).sum(0).tolist())),lod_quantiles=np.nanquantile(L,[0,.25,.5,.75,1]).tolist(),cv_quantiles=np.quantile(cv,[0,.25,.5,.75,1]).tolist())}
# Endpoint variability and developmental frequencies, preserving availability and pairing.
lods=np.empty((4,20,50,6));ps=np.empty_like(lods);freq=np.zeros((4,25,50,6),int);countrows=[];longrows=[];selected={}
for si,n in enumerate(SIZES):
 for rep in range(1,21):
  with np.load(raw(f'development/mapping_{rep:02}_n{n}.npz')) as a:
   av=a['available'];v=a['causal_lod'];p=a['causal_adjusted_p'];assert v.shape==(25,50,6)
   if si==0 and rep==1:available=av.copy()
   assert np.array_equal(av,available)
   selected[(rep,n)]=set(a['selected_indices'].tolist());assert len(selected[(rep,n)])==n
   if si:assert selected[(rep,SIZES[si-1])]<=selected[(rep,n)]
   # Check calibrated p-values directly against the stored family maxima.
   null=a['permutation_maxima'];direct=(1+(null[:,None]>=v[-1].reshape(1,-1)).sum(0))/1000
   # Constant measurements use an implementation placeholder p=1, equivalent here.
   # Scores were saved as float32 after p-values were calculated in float64.
   lo=np.nextafter(v[-1],-np.inf);hi=np.nextafter(v[-1],np.inf)
   pmin=(1+(null[:,None,None]>=hi).sum(0))/1000
   pmax=(1+(null[:,None,None]>=lo).sum(0))/1000
   assert np.all((p[-1]>=pmin)&(p[-1]<=pmax)), 'p-value outside float32 rounding envelope'
   assert np.array_equal(direct.reshape(50,6)<=.05,p[-1]<=.05)
   lods[si,rep-1]=v[-1];ps[si,rep-1]=p[-1];freq[si]+=((p<=.05)&av[:,:,None])
   for j,name in enumerate(NAMES):
    countrows.append(dict(n=n,population=rep,measurement=name,recovered=int((p[-1,j]<=.05).sum())))
    for k,l in enumerate(LOCI):longrows.append(dict(n=n,population=rep,measurement=name,locus=l,lod=float(v[-1,j,k]) if j!=19 else '',adjusted_p=float(p[-1,j,k])))
assert np.all(lods[:,:,19]==0);lods[:,:,19]=np.nan
write('replicate_endpoint_counts.csv',countrows);write('replicate_endpoint_lod.csv',longrows)
write('developmental_recovery.csv',[dict(n=n,age=t*5,id=j+1,measurement=NAMES[j],locus=l,available=int(available[t,j]),detected_populations=int(freq[si,t,j,k]) if available[t,j] else '',total_populations=20) for si,n in enumerate(SIZES) for t in range(25) for j in range(50) for k,l in enumerate(LOCI)])
records=[];sm=[]
for si,n in enumerate(SIZES):
 counts=(ps[si]<=.05).sum(-1)
 valid=np.arange(50)!=19
 # Avoid advanced indexing ambiguity: slice using an explicit take.
 q=np.quantile(np.take(lods[si],np.flatnonzero(valid),axis=1),[.25,.5,.75],axis=0)
 sm.append(dict(n=n,mean_recovered=float(counts.mean()),median_pair_median_lod=float(np.median(q[1])),median_pair_iqr=float(np.median(q[2]-q[0])),median_pair_normalized_iqr=float(np.median(q[2]-q[0])/n)))
 for j,name in enumerate(NAMES):records.append(dict(n=n,measurement=name,mean_recovered=float(counts[:,j].mean()),sd_recovered=float(counts[:,j].std(ddof=1))))
write('measurement_recovery.csv',records);summary['replicates']=sm;summary['normalized_iqr_reduction_percent']=100*(1-sm[-1]['median_pair_normalized_iqr']/sm[0]['median_pair_normalized_iqr'])
# Verify against historical endpoint summaries, not just rounded prose.
if not args.from_seed:
 old=read(R/'evidence/measurement-recovery-replicate-variability/measurement_summary.csv')
 for r in records:
  o=next(o for o in old if int(o['n'])==r['n'] and o['measurement']==r['measurement']);check([r['mean_recovered'],r['sd_recovered']],[float(o['mean_recovered']),float(o['sd_recovered'])])
# Panel curves: panel-specific permutation maxima, not a max over the whole menu.
panel_config=json.loads((R/'configs/panel_recovery.json').read_text())
panel_sizes=panel_config['sizes'];panelrows=[]
for arch in range(1,4):
 for rep in [0,1]:
  name=f'independent_{arch}_{rep}'
  path=raw(f'panels/{name}/curve.npz') if args.from_seed else R/f'evidence/panels/ideal/{name}.npz'
  with np.load(path) as a:
   counts=a['exceedances']
   assert counts.shape==(len(LOCI),panel_config['orderings'],len(panel_sizes))
   assert counts.max()<=panel_config['permutations']
   det=(1+counts)/(1+panel_config['permutations'])<=panel_config['alpha']
   for j,size in enumerate(panel_sizes):panelrows.append(dict(architecture=f'independent_{arch}',replicate=rep,size=size,recovery=float(det[:,:,j].mean())))
write('panel_population_curves.csv',panelrows)
curves=[]
for size in panel_sizes:
 archmeans=[np.mean([r['recovery'] for r in panelrows if r['size']==size and r['architecture']==f'independent_{a}']) for a in range(1,4)]
 curves.append(dict(size=size,recovery=float(np.mean(archmeans)),min_architecture=float(min(archmeans)),max_architecture=float(max(archmeans))))
write('panel_curves.csv',curves);summary['panel_recovery']={str(r['size']):r['recovery'] for r in curves}
# Dv: exact marker is architecture-specific, not the benchmark's marker index.
arch=json.loads((R/'configs/dv.json').read_text())['architecture'];marker=arch['markers'][int(np.flatnonzero(np.asarray(arch['B'])[:,5])[0])]
fresh=[]
for file in sorted(raw('dv-complementarity-mechanism/fresh').glob('*.npz')):
 with np.load(file) as a:
  if not args.from_seed:assert all(x['noise']==0 for x in json.loads(str(a['labels']))[:4])
  null=a['null_maxima'][:,:4].max(1)
  for j,test in enumerate(['U','green','joint','residual']):
   p=float((1+(null>=a['lod'][marker,j]).sum())/1000);fresh.append(dict(seed=int(a['seed']),test=test,p=p,detected=int(p<=.05)))
write('dv_fresh.csv',fresh);summary['dv_fresh']={t:sum(r['detected'] for r in fresh if r['test']==t) for t in ['U','green','joint','residual']};assert list(summary['dv_fresh'].values())==[0,0,7,6]
back=[]
for file in sorted(raw('dv-masking-intervention/populations').glob('*.npz')):
 with np.load(file) as a:
  null=a['null_maxima'].max(1)
  for si,scale in enumerate([0,.5,1,2]):
   for ti,test in enumerate(['U','green','joint','residual']):
    p=float((1+(null>=a['lod'][marker,si*4+ti]).sum())/1000);back.append(dict(seed=int(a['seed']),scale=scale,test=test,p=p,detected=int(p<=.05)))
write('dv_background.csv',back)
bs=[dict(scale=scale,test=test,detected_populations=sum(r['detected'] for r in back if r['scale']==scale and r['test']==test),total_populations=20) for scale in [0,.5,1,2] for test in ['U','green','joint','residual']];write('dv_background_summary.csv',bs)
if not args.from_seed:
 old=read(R/'evidence/dv-masking-intervention/background_summary.csv')
 for r in bs:assert r['detected_populations']==int(next(o for o in old if float(o['scale'])==r['scale'] and o['test']==r['test'])['detections'])
# Coarse acquisition tables are recalculated from per-population decisions/coefficients.
rows=read(evidence('k-measurement-mechanism/mapping.csv'));cs=[]
for width in [1,2,4,5,8,10,20,40]:
 for locus in LOCI:
  rr=[r for r in rows if r['measurement']==f'block_{width}' and r['locus']==locus];assert len(rr)==20
  cs.append(dict(width=width,locus=locus,detected_populations=sum(float(r['p'])<=.05 for r in rr),total_populations=20))
write('coarse_recovery.csv',cs)
rr=read(evidence('k-measurement-mechanism/coefficient_decomposition.csv'));co=[]
for locus in ['Du','Dv']:
 x=[r for r in rr if r['locus']==locus and r['effect']=='additive' and int(r['block_width'])==5];assert len(x)==20
 for r in x:check(float(r['native'])-float(r['variance'])-float(r['covariance']),float(r['coarse']))
 co.append(dict(locus=locus,**{key:float(np.mean([float(r[key]) for r in x])) for key in ['native','variance','covariance','coarse']}))
write('coarse_coefficients.csv',co)
pr=[r for r in read(evidence('coarse-graining/parameter_recovery.csv')) if r['model']=='phenotype'];write('parameter_prediction.csv',pr)
summary['parameter_prediction_source']='Frozen nested leave-population-out predictions. This quick command does not refit ridge models; scripts/refit_parameters.py does.'
if args.from_seed:summary['parameter_prediction_source']='Refitted from regenerated molecular fields with nested leave-population-out prediction.'
summary['checks']='Benchmark counts, nested samples, endpoint p-values, replicate summaries, panel curves, Dv counts, and coefficient identities checked.'
if args.from_seed:
 pilot=np.load(FRESH/'panels/independent_1_0/population.npz');y=pilot['measurements'][1][:,[2,10]]
 beta=json.loads((FRESH/'dv/pilot_fit.json').read_text())['beta']
 write('dv_pilot_points.csv',[dict(architecture='independent_1',replicate=0,individual=i,U=v[0],green=v[1],residual=v[1]-beta*v[0]) for i,v in enumerate(y)])
(B/'paper_numbers.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
