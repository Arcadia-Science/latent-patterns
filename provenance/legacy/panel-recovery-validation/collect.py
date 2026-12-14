"""Extract per-population metrics and paired-replicate complementarity.
Can run during the batch: incomplete cases are skipped and never summarized as
zero recovery. Final reports require all24 cases and complete extraction.
"""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import json,itertools
import numpy as np
import pandas as pd
O=Path(__file__).resolve().parents[1];ROOT=O.parents[1]
def read(p):return json.loads(Path(p).read_text())
def dump(p,x):Path(p).write_text(json.dumps(x,indent=2)+'\n')
def pvalues(lod,null):return np.stack([(1+(null>=v).sum(0))/(len(null)+1) for v in lod])

def one(a,r,cfg,panels):
 folder=O/'populations'/f'{a["name"]}_{r}';dest=folder/'metrics.json'
 if dest.exists():return read(dest)
 z=np.load(folder/'curve.npz');cp=pvalues(z['causal_lod'],z['null_maxima']);ch=cp<=.05;counts=ch.sum(0);ranks=z['ranks']
 meta=dict(architecture=a['name'],family=a['family'],draw=a['draw'],replicate=r,pilot=a['name']=='independent_1' and r==0)
 curve=[]
 for j,k in enumerate(cfg['panel_sizes']):
  curve.append(dict(**meta,size=k,recovery=float(counts[:,j].mean()/6),mean_loci=float(counts[:,j].mean()),complete_fraction=float(np.mean(counts[:,j]==6)),five_or_more=float(np.mean(counts[:,j]>=5)),panel_p05=float(np.quantile(counts[:,j]/6,.05)),panel_p95=float(np.quantile(counts[:,j]/6,.95)),rank_mean=float(ranks[:,j].mean())))
 z=np.load(folder/'pairs.npz');pv=pvalues(z['causal_lod'],z['null_maxima']);hi=pv<=.05;single=hi[:,:50];pair=hi[:,50:];mx=z['null_maxima'].max(1);fwp=np.stack([(1+(mx[:,None]>=v).sum(0))/(len(mx)+1) for v in z['causal_lod']]);fw=fwp<=.05
 ix=np.array(panels['small'][50:]);eligible=~single[:,ix[:,0]]&~single[:,ix[:,1]];joint=pair&eligible;robust=joint&fw[:,50:]
 z=np.load(folder/'removals.npz');rp=pvalues(z['causal_lod'],z['null_maxima']);rh=rp<=.05;N=len(panels['parents']);parent=np.array([v[0] for v in panels['children']]);removed=np.array([v[1] for v in panels['children']]);sz=np.array([panels['parent_metadata'][v]['size'] for v in parent]);before=rh[:,parent];after=rh[:,N:];loss=before&~after;gain=~before&after
 full=rh[:,N-1];fullmask=parent==N-1;full_loss=loss[:,fullmask];full_reduced=after[:,fullmask]
 B=np.array(a['B']);D=np.array(a['D']);C=np.array(a['C']);params=['a','b','k','mu','Du','Dv'];loci=[]
 for l,m in enumerate(a['markers']):
  affected=np.where(abs(B[l])+abs(D[l])>1e-12)[0];label=params[affected[0]] if a['family']=='independent' and len(affected)==1 and not np.any(C) else ''
  loci.append(dict(**meta,locus=l+1,marker=m,target_parameter=label,standalone_count=int(single[l].sum()),joint_only_count=int(joint[l].sum()),robust_joint_only_count=int(robust[l].sum()),eligible_pair_count=int(eligible[l].sum()),joint_dependent=bool(not single[l].any() and robust[l].any()),full_recovered=bool(full[l]),full_critical_assays=int(full_loss[l].sum()),single_U_expression=bool(single[l,0]),without_U_full_detected=bool(full_reduced[l,0]),any_single_without_U=bool(single[l,1:].any()),any_pair_without_U=bool(pair[l,(ix[:,0]!=0)&(ix[:,1]!=0)].any())))
 removal=[]
 for k in cfg.get('removal_sizes',[5,10,20,50]):
  sel=sz==k;den=int(before[:,sel].sum());total=6*int(sel.sum())
  removal.append(dict(**meta,size=k,contexts=total,detected_parent_contexts=den,loss_count=int(loss[:,sel].sum()),gain_count=int(gain[:,sel].sum()),loss_conditional=float(loss[:,sel].sum()/den) if den else None,loss_unconditional=float(loss[:,sel].mean()),gain_unconditional=float(gain[:,sel].mean())))
 # Per-assay removal summaries remain stratified by size; do not pool the full
 # panel once with200 overlapping small panels as if equal replicates.
 assayrows=[]
 for k in [5,10,20,50]:
  for j,name in enumerate(cfg['names']):
   sel=(sz==k)&(removed==j);den=int(before[:,sel].sum())
   assayrows.append(dict(**meta,size=k,assay_id=j+1,assay=name,detected_parent_contexts=den,loss_count=int(loss[:,sel].sum()),loss_conditional=float(loss[:,sel].sum()/den) if den else None,contexts=6*int(sel.sum())))
 np.savez_compressed(folder/'decisions.npz',curve=ch,single=single,pair=pair,joint=joint,robust_joint=robust,family_pair=fw[:,50:],family_single=fw[:,:50],full=full,full_loss=full_loss,full_reduced=full_reduced,pair_pvalues=pv[:,50:],pair_family_pvalues=fwp[:,50:])
 result=dict(curve=curve,loci=loci,removal=removal,assay_removal=assayrows)
 dump(dest,result);return result

def main():
 cfg=read(O/'protocol.json');panels=read(ROOT/'outputs/assay-complementarity-pilot/panels.json');data=[];available=[]
 for a in cfg['architectures']:
  for r in [0,1]:
   folder=O/'populations'/f'{a["name"]}_{r}'
   if not (folder/'complete.json').exists():continue
   data.append(one(a,r,cfg,panels));available.append((a,r))
 for key,name in [('curve','population_curves.csv'),('loci','locus_metrics.csv'),('removal','population_removal.csv'),('assay_removal','assay_removal.csv')]:
  if data:pd.DataFrame([row for d in data for row in d[key]]).to_csv(O/name,index=False)
 # Reproducibility is within architecture/causal marker, across its two samples.
 concordance=[];pair_repeat=[];fixed=[];independent=[];ix=np.array(panels['small'][50:]);pair_lookup={tuple(v):j for j,v in enumerate(ix)}
 for a in cfg['architectures']:
  folders=[O/'populations'/f'{a["name"]}_{r}' for r in [0,1]]
  if not all((f/'decisions.npz').exists() for f in folders):continue
  d=[np.load(f/'decisions.npz') for f in folders]
  for l,m in enumerate(a['markers']):
   for metric in ['single','joint','robust_joint']:
    yes=[x[metric][l] for x in d];both=yes[0]&yes[1];either=yes[0]|yes[1]
    concordance.append(dict(architecture=a['name'],family=a['family'],draw=a['draw'],locus=l+1,marker=m,metric=metric,count_rep0=int(yes[0].sum()),count_rep1=int(yes[1].sum()),both=int(both.sum()),either=int(either.sum()),Jaccard=float(both.sum()/either.sum()) if either.any() else None))
   both=d[0]['joint'][l]&d[1]['joint'][l];rboth=d[0]['robust_joint'][l]&d[1]['robust_joint'][l]
   for j,(first,second) in enumerate(ix):
    pair_repeat.append(dict(architecture=a['name'],family=a['family'],draw=a['draw'],locus=l+1,pair_index=j,assay_a_id=int(first)+1,assay_b_id=int(second)+1,joint_both=bool(both[j]),robust_joint_both=bool(rboth[j])))
  if a['family']=='independent':
   B=np.array(a['B']);dv=int(np.where(B[:,5]!=0)[0][0]);aa=int(np.where(B[:,0]!=0)[0][0])
   for r in [0,1]:
    label='pilot' if a['name']=='independent_1' and r==0 else ('same_architecture_repeat' if a['name']=='independent_1' else 'new_architecture')
    independent.append(dict(architecture=a['name'],draw=a['draw'],replicate=r,evaluation=label,a_standalone_U=bool(d[r]['single'][aa,0]),a_other_standalones=int(d[r]['single'][aa,1:].sum()),a_full=bool(d[r]['full'][aa]),a_full_without_U=bool(d[r]['full_reduced'][aa,0]),a_joint_only_pairs=int(d[r]['joint'][aa].sum()),Dv_standalones=int(d[r]['single'][dv].sum()),Dv_joint_only_pairs=int(d[r]['joint'][dv].sum()),Dv_robust_joint_pairs=int(d[r]['robust_joint'][dv].sum())))
    for spec in cfg['fixed_Dv_pairs']:
     j=pair_lookup[(spec['assay_a_id']-1,spec['assay_b_id']-1)]
     fixed.append(dict(architecture=a['name'],draw=a['draw'],replicate=r,evaluation=label,**spec,joint_only=bool(d[r]['joint'][dv,j]),robust_joint=bool(d[r]['robust_joint'][dv,j]),pair_detected=bool(d[r]['pair'][dv,j]),pair_p=float(d[r]['pair_pvalues'][dv,j]),family_pair_p=float(d[r]['pair_family_pvalues'][dv,j])))
 if concordance:pd.DataFrame(concordance).to_csv(O/'replicate_concordance.csv',index=False)
 if pair_repeat:pd.DataFrame(pair_repeat).to_csv(O/'pair_reproducibility.csv',index=False)
 if fixed:pd.DataFrame(fixed).to_csv(O/'fixed_pilot_Dv_pairs.csv',index=False)
 if independent:pd.DataFrame(independent).to_csv(O/'independent_pilot_hypotheses.csv',index=False)
 dump(O/'extraction_status.json',dict(populations=len(data),expected=24,complete=len(data)==24))
 print('EXTRACTED',len(data),'/24',flush=True)
if __name__=='__main__':main()
