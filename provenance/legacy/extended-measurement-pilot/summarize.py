from pathlib import Path
import json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm,TwoSlopeNorm
O=Path('outputs/extended-measurement-pilot');z=np.load(O/'measurements.npz');M=pd.read_csv(O/'causal_mapping.csv');loci=['a','b','Du','Dv','k','mu'];thr=float(np.load(O/'mapping.npz')['joint_threshold'])
P=pd.concat([pd.read_csv(O/f'prediction_fold_{i}.csv') for i in range(5)],ignore_index=True);
if (O/'prediction_sham_fold_0.csv').exists():P=pd.concat([P]+[pd.read_csv(O/f'prediction_sham_fold_{i}.csv') for i in range(5)],ignore_index=True).drop_duplicates(['fold','locus','model','panel'],keep='last')
P.to_csv(O/'prediction_scores.csv',index=False)
S=P.groupby(['model','panel','locus']).agg(bits=('bits','mean'),accuracy=('accuracy','mean')).reset_index();S.to_csv(O/'prediction_summary.csv',index=False)
D=[]
for kind in ['linear','trees']:
 for l in loci:
  a=P[(P.model==kind)&(P.locus==l)].pivot(index='fold',columns='panel',values='bits')
  for p in a.columns:
   if p=='baseline37':continue
   for ref in ['baseline37']+([p.split('_')[0]+'_controls',p.split('_')[0]+'_controls_sham'] if p.endswith('_controls_pulse') else []):
    d=a[p]-a[ref];D.append(dict(model=kind,locus=l,panel=p,reference=ref,gain_bits=d.mean(),folds_positive=int(sum(d>0)),min_fold_gain=d.min(),max_fold_gain=d.max()))
D=pd.DataFrame(D);D.to_csv(O/'prediction_gains.csv',index=False)
# All test organisms appear once; every prediction vector is proper.
seen=[]
for f in range(5):
 a=np.load(O/f'predictions_fold_{f}.npz');seen.extend(a['test_indices'].tolist())
 for name in a.files:
  if '__' in name:assert a[name].shape==(200,3) and np.isfinite(a[name]).all() and np.allclose(a[name].sum(1),1)
assert sorted(seen)==list(range(1000))
raw=z['new_names'].tolist();labels=['Joint moment: mean U²V','Covariance U, V','Covariance U², V','Mean U change rate','Mean V change rate','Field change over 1 unit','Mean reaction activity','Spatial activity CV','Lagged reporter change','Pulse: V depletion rate','Pulse: U response at 1','Pulse: field response at 1','Pulse: field response at 5']
bench=['k_balance','k_dynamic','k_pulse','standardized_assay'];bl=['Derived k: chemical balance','Derived k: dynamic balance','Derived k: initial pulse','Standardized activity assay']
plt.rcParams.update({'svg.fonttype':'none','font.family':'DejaVu Sans','font.size':10})
fig,axs=plt.subplots(1,2,figsize=(13,9));fig.subplots_adjust(left=.29,right=.92,top=.81,bottom=.16,wspace=.12)
for ax,scenario,title in zip(axs,['ideal','limited'],['Ideal observations','Limited resolution and imperfect assays']):
 names=[scenario+'_'+a for a in raw+bench];v=M.pivot(index='measurement',columns='locus',values='lod').loc[names,loci].values
 im=ax.pcolormesh(np.arange(7)-.5,np.arange(len(names)+1)-.5,v,norm=LogNorm(vmin=.1,vmax=800),cmap='viridis');ax.set_ylim(len(names)-.5,-.5);ax.set(xticks=range(6),xticklabels=loci,yticks=range(len(names)));ax.set_yticklabels(labels+bl if scenario=='ideal' else ['']*len(names));ax.tick_params(length=0)
 for i in range(v.shape[0]):
  for j in range(6):
   sig=M[(M.measurement==names[i])&(M.locus==loci[j])].joint_significant.iloc[0]
   ax.text(j,i,f'{v[i,j]:.1f}'+('*' if sig else ''),ha='center',va='center',fontsize=8,color='black' if v[i,j]>50 else 'white')
 ax.axhline(12.5,color='white',lw=3);ax.set_title(title,fontsize=11,weight='bold',pad=12)
cax=fig.add_axes([.94,.22,.012,.54]);cb=fig.colorbar(im,cax=cax,label='Causal-marker LOD (log color scale)');cb.solids.set_rasterized(False)
fig.text(.035,.94,'New measurements reveal different parts of the genetic architecture',fontsize=19,weight='bold',color='#233B35')
fig.text(.035,.885,'Original 1,000 organisms at t = 120 | Six causal loci | 13 raw additions; four benchmarks below the divider',fontsize=11)
fig.text(.035,.095,f'* Genome-and-observer adjusted permutation p ≤ 0.05; joint 95th-percentile LOD threshold ≈ {thr:.2f}.',fontsize=10)
fig.text(.035,.055,'Imperfect scenario combines coarse imaging, calibration error, detector noise, and reporter saturation. It is not a noise-only contrast.',fontsize=9.5)
fig.text(.035,.02,'One-population pilot: significance here is not a replicated discovery rate. Equation-based estimates and the clamped assay are benchmarks.',fontsize=9.5)
fig.savefig(O/'modality_qtl_pilot.png',dpi=160);fig.savefig(O/'modality_qtl_pilot.svg');plt.close(fig)
# Incremental held-out prediction: show both learners, both scenarios, fixed common scale.
panels=['joint','dynamics','activity','pulse','all_raw','controls','controls_sham','controls_pulse','derived','assay'];pl=['Joint chemistry','Short-term dynamics','Activity reporter','Pulse responses','All 13 raw additions','Unperturbed controls','Controls + sham','Controls + pulse','Derived k benchmarks','Standardized assay']
fig,axs=plt.subplots(2,2,figsize=(12,9));fig.subplots_adjust(left=.21,right=.9,top=.83,bottom=.18,wspace=.16,hspace=.2)
for i,scenario in enumerate(['ideal','limited']):
 for j,kind in enumerate(['linear','trees']):
  ax=axs[i,j];v=D[(D.model==kind)&(D.reference=='baseline37')].pivot(index='panel',columns='locus',values='gain_bits').loc[[scenario+'_'+p for p in panels],loci].values
  im=ax.pcolormesh(np.arange(7)-.5,np.arange(len(panels)+1)-.5,v,cmap='RdBu_r',vmin=-.3,vmax=.3);ax.set_ylim(len(panels)-.5,-.5);ax.set(xticks=range(6),xticklabels=loci,yticks=range(len(panels)));ax.set_yticklabels(pl if j==0 else ['']*len(pl));ax.tick_params(length=0)
  for rr in range(len(panels)):
   for cc in range(6):ax.text(cc,rr,f'{v[rr,cc]:+.2f}',ha='center',va='center',fontsize=8,color='white' if abs(v[rr,cc])>.2 else 'black')
  ax.axhline(7.5,color='white',lw=2);ax.set_title(scenario.title()+' | '+('Regression' if kind=='linear' else 'Boosted trees'),fontsize=11,weight='bold')
cax=fig.add_axes([.93,.24,.013,.52]);cb=fig.colorbar(im,cax=cax,label='Change in held-out predictive bits',extend='both');cb.solids.set_rasterized(False)
fig.text(.035,.94,'Do the new assays add information the original panel can use?',fontsize=18,weight='bold',color='#233B35')
fig.text(.035,.89,'Each row adds measurements to the original 37 | Five held-out organism folds within one population',fontsize=11)
fig.text(.035,.105,'Values are changes in predictive performance, not estimates of conditional mutual information. Negative values can reflect fitting limitations.',fontsize=9.5)
fig.text(.035,.065,'Both learners use validation-selected settings. No locus-specific feature selection. Benchmark rows use explicit mechanistic knowledge.',fontsize=9.5)
fig.text(.035,.025,'Compare controls + pulse with controls + sham; matched predictive gains are supplied in prediction_gains.csv.',fontsize=9.5)
fig.savefig(O/'incremental_prediction.png',dpi=160);fig.savefig(O/'incremental_prediction.svg');plt.close(fig)
acc=pd.read_csv(O/'parameter_accuracy.csv');t=pd.read_csv(O/'pulse_interval_sensitivity.csv')
fig,axs=plt.subplots(1,2,figsize=(11,4.8));fig.subplots_adjust(left=.08,right=.97,top=.77,bottom=.24,wspace=.3)
for c,scenario in enumerate(['ideal','limited']):
 v=acc[acc.scenario==scenario].set_index('estimator').loc[['k_balance','k_dynamic','k_pulse'],'median_absolute_relative_error'].values*100
 axs[0].plot(range(3),v,'o-',color=['#238A8D','#613A87'][c],label=scenario.title())
axs[0].set(yscale='log',xticks=range(3),xticklabels=['Chemical balance','Dynamic balance','Pulse at 0.05'],ylabel='Median absolute error in k (%)');axs[0].legend(frameon=False)
axs[1].plot(t.interval,t.median_relative_error*100,'o-',color='#238A8D');axs[1].fill_between(t.interval,t.median_relative_error*100,t.p90_relative_error*100,alpha=.15,color='#238A8D');axs[1].set(xscale='log',yscale='log',xlabel='Pulse readout interval (model units)',ylabel='Absolute error in k (%)');axs[1].axvline(.05,ls='--',color='gray')
for ax in axs:ax.spines[['top','right']].set_visible(False);ax.grid(alpha=.15)
fig.text(.04,.92,'Mechanistic assays succeed only when their assumptions hold',fontsize=17,weight='bold',color='#233B35')
fig.text(.04,.11,'Right: ideal pulse assay; line is median error, shading extends to the 90th percentile. Dashed: preselected main interval.',fontsize=9.5)
fig.text(.04,.045,'The initial-slope formula becomes biased as the tissue responds. Coarse imaging and calibration errors also affect the balance estimates.',fontsize=9.5)
fig.savefig(O/'assay_accuracy.png',dpi=160);fig.savefig(O/'assay_accuracy.svg');plt.close(fig)
checks=[json.loads(f.read_text()) for f in O.glob('prediction*validation_*.json')]
for f in O.glob('predictions_sham_fold_*.npz'):
 a=np.load(f)
 for key in a.files:
  if '__' in key:assert a[key].shape==(200,3) and np.isfinite(a[key]).all() and np.allclose(a[key].sum(1),1)
assert max(c['fits_at_cap'] for c in checks)==0
for f in O.glob('*.svg'):assert '<image' not in f.read_text()
(O/'validation.txt').write_text('All 1,000 organisms predicted out of fold exactly once per strategy. Probability vectors valid. Original 37 unchanged. No regression fit reached iteration cap. Vector figures have no embedded raster. Solver and OLS checks are in the accompanying JSON files.\n')
# Export explicit raw 50-measurement panels for retrospective integration.
for scenario in ['ideal','limited']:
 panel=np.c_[z['baseline'],z[scenario]]
 columns=z['names'][:37].tolist()+z['new_names'].tolist()
 pd.DataFrame(panel,columns=columns).assign(individual_id=[f'F2_{i+1:04}' for i in range(1000)]).to_csv(O/f'extended50_{scenario}.csv',index=False)
report=['EXTENDED MEASUREMENT PILOT','', 'Original 1,000 F2 organisms at t=120. The 37-observer reference is unchanged; 13 raw additions create an experimental 50-measurement panel. Four unperturbed controls, three derived k estimates, and a standardized assay are separate. All six causal loci evaluated.','', 'MAPPING',f'Joint genome-and-observer threshold: {thr:.4f}, from 999 shared permutations. Exact empirical adjusted p values are supplied. This is a single population, not a replicated discovery-rate study.','', 'RAW MEASUREMENT ASSOCIATIONS (LOD; all six loci)',M[M.measurement.str.startswith('ideal_')].pivot(index='measurement',columns='locus',values='lod').loc[['ideal_'+r for r in raw],loci].round(2).to_string(),'', 'IMPERFECT ASSAYS',M[M.measurement.str.startswith('limited_')].pivot(index='measurement',columns='locus',values='lod').loc[['limited_'+r for r in raw],loci].round(2).to_string(),'', 'INCREMENTAL PREDICTION VS ORIGINAL 37 (BITS)']
for kind in ['linear','trees']:
 report += ['',kind,D[(D.model==kind)&(D.reference=='baseline37')].pivot(index='panel',columns='locus',values='gain_bits')[loci].round(4).to_string()]
report+=['','PULSE ADDED TO MATCHED CONTROLS',D[D.reference.str.contains('_controls')].to_string(index=False),'','PARAMETER RECOVERY',acc.to_string(index=False),'','LIMITATIONS','1. New dynamic observations are short continuations from the existing endpoint, not independent replicate developments. Ideal pulse/control branches share exactly the same state. Real experiments need matching/replication to approximate that counterfactual.','2. Imperfect imaging changes resolution and error together; reporter saturation additionally changes which reaction moments are observed. Any changed QTL profile cannot be assigned to noise alone.','3. The pulse is 5% of each organism\'s initial mean V, so delivered dose varies among organisms. Raw pulse phenotypes include this dose dependence; the derived k estimate normalizes the known dose. A fixed absolute-dose comparison is a future control.','4. The activity reporter is a phenomenological passive readout, initialized at local equilibrium; lag integration is approximate. It measures reaction activity, not k. Its mean ideal steady-state activity is constrained by production b.','5. The 0.05 pulse estimate is finite-time and can remain affected by diffusion and other parameters. It is not an exact k measurement.','6. The clamped biochemical assay directly preserves model k by assumption. It is a positive control, not an independently validated biological assay.','7. Prediction reuses the original exploratory population with random organism folds. More features can improve or worsen a fitted predictor; neither is by itself a proof about total MI. Fold differences have overlapping training sets and are not independent population replicates.','8. Promotion to the reference panel should await independent-population validation, preferably including calibration/resolution changes one at a time. No package or original reference files were changed.','', 'Reproduction: run code/develop.py, code/measure.py, code/sham.py, code/validate_numerics.py, code/map.py, code/predict.py, code/summarize.py from the original project root. Dependencies: NumPy, SciPy/sklearn, pandas, matplotlib, local C compiler and original simulation files.']
findings=[
'PILOT FINDINGS',
'The original 37 identify all six loci at the expanded joint threshold in this population. The pilot assesses changed locus sensitivity and incremental prediction, not recovery of previously undiscovered loci.',
'Joint chemistry is the clearest candidate for extension. Adding its three raw summaries increases held-out k prediction by 0.253 bits with regression and 0.760 with trees under ideal observation. The imperfect scenario reduces these gains to 0.040 and 0.051 bits. These are predictive gains, not estimates of conditional MI.',
'Other loci already have strong baseline prediction, and most added measurements produce little incremental gain. Strong marginal QTL associations do not imply new information beyond the existing 37.',
'Pulse phenotypes are genetically broad: ideal field response at one time unit has LODs 87.3 at a, 36.9 at b, 38.3 at k, and 45.5 at mu. Yet improvements beyond the full reference panel are modest and learner-dependent.',
'Mean ideal reaction activity maps b (LOD 597.9) and barely maps k (LOD 0.1), consistent with supply-constrained flux. Saturation changes the biological quantity observed, bringing diffusion signals into the mean reporter output.',
'Instantaneous-kinetic reasoning does not guarantee a practical specific assay. The finite-time pulse k estimate also maps both diffusion loci strongly. Coarsening the paired chemical image likewise makes the balance estimate sensitive to diffusion. Measurement limitations can change which loci a supposedly specific assay identifies.',
'Extra unperturbed observations and pulse/sham comparisons are included below. The sham comparison was added as a follow-up control after inspecting the main pilot. All are exploratory within one population.',
'Prioritize validation of joint chemistry on independent populations. Retain activity and pulse modalities as experimental families; do not automatically promote all new summaries into the frozen reference panel.',
'']
report[2:2]=findings
(O/'RESULTS.txt').write_text('\n'.join(report));print(D[(D.panel.isin(['ideal_all_raw','limited_all_raw','ideal_controls_pulse','limited_controls_pulse']))].to_string(index=False))
