from pathlib import Path
import sys,json,hashlib,zipfile
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
O=Path('outputs/extended-panel-validation');R=Path('outputs/measurement-panel-v1.0.0');sys.path.insert(0,str(R/'code'))
from panel import BASE_NAMES,NEW_NAMES
LOCI=['a','b','Du','Dv','k','mu'];names=BASE_NAMES+['ideal_'+x for x in NEW_NAMES]+['limited_'+x for x in NEW_NAMES]
# Verify frozen implementation unchanged after independent validation.
manifest=json.loads((R/'manifest.json').read_text())
for rel,h in manifest['sha256'].items():assert hashlib.sha256((R/rel).read_bytes()).hexdigest()==h
# Source/protocol lock made before fresh population generation.
am=json.loads((O/'analysis_manifest.json').read_text())
for rel,h in am['sha256'].items():assert hashlib.sha256(Path(rel).read_bytes()).hexdigest()==h
rows=[];panelrows=[];checks=[]
sets={'baseline37':np.arange(37),'ideal50':np.arange(50),'limited50':np.r_[np.arange(37),np.arange(50,63)]}
for rep in range(1,21):
 z=np.load(O/'populations'/f'population_{rep:02}.npz');assert int(z['seed'])==2027100700+rep;assert z['baseline'].shape==(1000,37) and z['ideal'].shape==(1000,13)
 for n in [1000,250]:
  f=np.load(O/'populations'/f'mapping_{rep:02}_n{n}.npz');m={k:f[k] for k in ['causal_joint_p','causal_genome_p','lod','threshold','OLS_error']};f.close()
  for j,name in enumerate(names):
   for l,loc in enumerate(LOCI):rows.append(dict(population=rep,n=n,measurement=name,locus=loc,detected=bool(m['causal_joint_p'][l,j]<=.05),genome_only_detected=bool(m['causal_genome_p'][l,j]<=.05),lod=float(m['lod'][[29,239,449,659,834,964][l],j]),joint_p=float(m['causal_joint_p'][l,j])))
  for panel,ix in sets.items():
   for l,loc in enumerate(LOCI):panelrows.append(dict(population=rep,n=n,panel=panel,locus=loc,detected=bool(np.any(m['causal_joint_p'][l,ix]<=.05))))
  checks.append(dict(population=rep,n=n,threshold=float(m['threshold']),OLS_error=float(m['OLS_error'])))
M=pd.DataFrame(rows);PM=pd.DataFrame(panelrows);M.to_csv(O/'measurement_recovery_by_population.csv',index=False);PM.to_csv(O/'panel_recovery_by_population.csv',index=False);pd.DataFrame(checks).to_csv(O/'calibration_checks.csv',index=False)
def wilson(k,n=20):
 z=1.95996398454;p=k/n;d=1+z*z/n;mid=(p+z*z/(2*n))/d;half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d;return mid-half,mid+half
summary=[]
for key,g in M.groupby(['n','measurement','locus']):
 k=g.detected.sum();lo,hi=wilson(k);summary.append(dict(zip(['n','measurement','locus'],key))|dict(recovered=int(k),populations=20,rate=k/20,ci_low=lo,ci_high=hi,mean_lod=g.lod.mean(),median_lod=(g.lod.median() if g.lod.notna().any() else np.nan),genome_only_rate=g.genome_only_detected.mean()))
MS=pd.DataFrame(summary);MS.to_csv(O/'measurement_recovery_summary.csv',index=False)
ps=[]
for key,g in PM.groupby(['n','panel','locus']):
 k=g.detected.sum();lo,hi=wilson(k);ps.append(dict(zip(['n','panel','locus'],key))|dict(recovered=int(k),rate=k/20,ci_low=lo,ci_high=hi))
PS=pd.DataFrame(ps);PS.to_csv(O/'panel_recovery_summary.csv',index=False)
P=pd.concat([pd.read_csv(O/'populations'/f'prediction_{rep:02}.csv') for rep in range(1,21)],ignore_index=True);assert len(P)==20*6*2*21;P.to_csv(O/'prediction_scores.csv',index=False)
P.groupby(['model','panel','locus']).agg(mean_bits=('bits','mean'),mean_accuracy=('accuracy','mean')).reset_index().to_csv(O/'prediction_summary.csv',index=False)
rng=np.random.default_rng(300071);boot=rng.integers(20,size=(5000,20));drows=[];popdiff=[]
for (kind,l),g in P.groupby(['model','locus']):
 a=g.pivot(index='population',columns='panel',values='bits').sort_index()
 for panel in a.columns:
  if panel=='baseline37':continue
  refs=['baseline37']+([panel.split('_')[0]+'_controls_sham'] if panel.endswith('_controls_pulse') else [])
  for ref in refs:
   d=(a[panel]-a[ref]).values;ci=np.quantile(d[boot].mean(1),[.025,.975]);drows.append(dict(model=kind,locus=l,panel=panel,reference=ref,mean_gain=d.mean(),ci_low=ci[0],ci_high=ci[1],populations_positive=int(sum(d>0)),min_population_gain=d.min(),max_population_gain=d.max()))
   for rep,v in enumerate(d,1):popdiff.append(dict(population=rep,model=kind,locus=l,panel=panel,reference=ref,gain=v))
D=pd.DataFrame(drows);D.to_csv(O/'prediction_gains.csv',index=False);pd.DataFrame(popdiff).to_csv(O/'prediction_gains_by_population.csv',index=False)
plt.rcParams.update({'svg.fonttype':'none','font.family':'DejaVu Sans','font.size':10})
# Main discovery comparison, common adjustment across both candidate extensions.
fig,axs=plt.subplots(1,2,figsize=(11,5.2));fig.subplots_adjust(left=.08,right=.98,top=.76,bottom=.28,wspace=.15)
for ax,n in zip(axs,[1000,250]):
 for j,(panel,color,label) in enumerate([('baseline37','#929292','Original 37'),('ideal50','#238A8D','Ideal 50'),('limited50','#613A87','Limited 50')]):
  q=PS[(PS.n==n)&(PS.panel==panel)].set_index('locus').loc[LOCI];xx=np.arange(6)+(j-1)*.18
  ax.errorbar(xx,q.rate,yerr=np.maximum(0,np.array([q.rate-q.ci_low,q.ci_high-q.rate])),fmt='o',ms=5,color=color,capsize=2,label=label)
 ax.set(xticks=range(6),xticklabels=LOCI,ylim=(-.04,1.06),title=f'n = {n} per population');ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.15)
axs[0].set_ylabel('Fraction of populations recovering locus');fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.52,.13),ncol=3,frameon=False)
fig.text(.045,.93,'Does extending the panel improve causal-locus recovery?',fontsize=17,weight='bold',color='#233B35');fig.text(.045,.85,'20 fresh populations | Genome-and-observer permutation adjustment shared by all comparisons',fontsize=10.5)
fig.text(.045,.075,'Any significant trait in each panel counts as recovery at the known causal marker. Bars: 95% Wilson intervals over 20 populations.',fontsize=9)
fig.text(.045,.028,'The n = 250 analysis uses a fixed subsample of each n = 1,000 population. It is a secondary power comparison.',fontsize=9)
fig.savefig(O/'panel_recovery.png',dpi=170,bbox_inches='tight');fig.savefig(O/'panel_recovery.svg',bbox_inches='tight');plt.close(fig)
# Full frozen panel, primary n=250 per-observer comparison; n1000 also saved.
def heat(n):
 defs=pd.read_csv(R/'measurement_definitions.csv');labels=defs.label.tolist()
 labels=[f'{i+1:02} '+(lab if len(lab)<43 else lab[:40]+'…') for i,lab in enumerate(labels)]
 fig,axs=plt.subplots(1,2,figsize=(12,17));fig.subplots_adjust(left=.37,right=.93,top=.90,bottom=.07,wspace=.12)
 for ax,scenario in zip(axs,['ideal','limited']):
  keys=BASE_NAMES+[scenario+'_'+a for a in NEW_NAMES];v=MS[(MS.n==n)].pivot(index='measurement',columns='locus',values='rate').loc[keys,LOCI].values
  im=ax.pcolormesh(np.arange(7)-.5,np.arange(51)-.5,v,cmap='viridis',vmin=0,vmax=1);ax.set_ylim(49.5,-.5);ax.set(xticks=range(6),xticklabels=LOCI,yticks=range(50));ax.set_yticklabels(labels if scenario=='ideal' else ['']*50,fontsize=8);ax.tick_params(length=0);ax.axhline(36.5,color='white',lw=3);ax.set_title(scenario.title()+' implementation',weight='bold')
  for i in range(50):
   for j in range(6):ax.text(j,i,str(round(v[i,j]*20)),ha='center',va='center',fontsize=7,color='black' if v[i,j]>.65 else 'white')
 cax=fig.add_axes([.95,.18,.012,.62]);cb=fig.colorbar(im,cax=cax,label='Discovery fraction');cb.solids.set_rasterized(False)
 fig.text(.04,.96,f'Frozen 50-measurement panel: independent recovery at n = {n}',fontsize=17,weight='bold',color='#233B35');fig.text(.04,.925,'Numbers show populations recovering each causal locus out of 20. Divider separates the original 37 from the 13 extensions.',fontsize=9.5)
 fig.text(.04,.035,'All cells use the common genome-and-observer adjustment. Legacy optical pattern category measures presence, not morphology.',fontsize=9)
 fig.savefig(O/f'all50_recovery_n{n}.png',dpi=140,bbox_inches='tight');fig.savefig(O/f'all50_recovery_n{n}.svg',bbox_inches='tight');plt.close(fig)
heat(250);heat(1000)
# Generalization of the locked pilot-trained predictor.
fams=['joint','dynamics','activity','pulse','all_raw'];fl=['Joint chemistry','Short-term dynamics','Activity reporter','Pulse responses','All 13 additions']
fig,axs=plt.subplots(2,2,figsize=(12,7.5));fig.subplots_adjust(left=.20,right=.91,top=.81,bottom=.21,wspace=.15,hspace=.3)
for i,scenario in enumerate(['ideal','limited']):
 for j,kind in enumerate(['linear','trees']):
  ax=axs[i,j];q=D[(D.model==kind)&(D.reference=='baseline37')].set_index(['panel','locus']);v=np.array([[q.loc[(scenario+'_'+f,l),'mean_gain'] for l in LOCI] for f in fams])
  im=ax.pcolormesh(np.arange(7)-.5,np.arange(6)-.5,v,cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-.2,vcenter=0,vmax=.8));ax.set_ylim(4.5,-.5);ax.set(xticks=range(6),xticklabels=LOCI,yticks=range(5));ax.set_yticklabels(fl if j==0 else ['']*5);ax.tick_params(length=0)
  for r in range(5):
   for c in range(6):ax.text(c,r,f'{v[r,c]:+.2f}',ha='center',va='center',fontsize=9,color='white' if v[r,c]>.55 else 'black')
  ax.set_title(scenario.title()+' | '+('Regression' if kind=='linear' else 'Boosted trees'),fontsize=11,weight='bold')
cax=fig.add_axes([.94,.28,.013,.44]);cb=fig.colorbar(im,cax=cax,label='Mean added predictive bits',extend='both');cb.solids.set_rasterized(False)
fig.text(.04,.94,'Do the pilot’s predictive gains generalize to new populations?',fontsize=17,weight='bold',color='#233B35');fig.text(.04,.87,'Predictors fitted only on the original 1,000 organisms; tested without refitting on 20 new populations',fontsize=10.5)
fig.text(.04,.12,'Every value compares an extension against the original 37 using the same locked learner and test organisms.',fontsize=10)
fig.text(.04,.075,'These are predictive gains, not total or conditional mutual information. Negative gains may reflect fitting limitations.',fontsize=10)
fig.text(.04,.03,'Population-level paired bootstrap intervals and sign counts, plus matched pulse-versus-sham comparisons, are supplied as tables.',fontsize=9.5)
fig.savefig(O/'prediction_generalization.png',dpi=170,bbox_inches='tight');fig.savefig(O/'prediction_generalization.svg',bbox_inches='tight');plt.close(fig)
for f in O.glob('*.svg'):assert '<image' not in f.read_text()
with zipfile.ZipFile(R.parent/(R.name+'.zip'),'w',zipfile.ZIP_DEFLATED) as archive:
 for rel in manifest['sha256']:archive.write(R/rel,arcname=R.name+'/'+rel)
 archive.write(R/'manifest.json',arcname=R.name+'/manifest.json')
report=['INDEPENDENT VALIDATION OF MEASUREMENT PANEL v1.0.0','', '20 fresh F2 populations, 1,000 organisms each; seeds 2027100701..2027100720. No validation genotypes used to train or choose predictor settings. Original pilot and previous twenty populations excluded. Same architecture as the pilot; this is independent simulation replication, not biological validation.','', 'PANEL-LEVEL DISCOVERY (counts out of 20; common genome-and-observer calibration)',PS.pivot(index=['n','panel'],columns='locus',values='recovered')[LOCI].to_string(),'', 'ADDED PREDICTIVE BITS (mean across fresh populations)']
for kind in ['linear','trees']:report+=['',kind,D[(D.model==kind)&(D.reference=='baseline37')].pivot(index='panel',columns='locus',values='mean_gain')[LOCI].round(4).to_string()]
report+=['','PULSE VERSUS MATCHED SHAM (paired gains)',D[D.reference.str.endswith('_controls_sham')].round(5).to_string(index=False),'', 'INTERPRETATION AND LIMITS','The 50 are fixed raw observations; controls, inferred kinetic parameters and standardized assay remain separate. The ideal/limited implementations of the extension preserve the original 37 unchanged.','Panel-level discovery can saturate even when individual observers differ greatly. A more predictive measurement need not increase the number of loci discovered at n=1000. n=250 was prespecified to probe that distinction.','The common correction spans 63 unique trait columns: baseline37 plus both 13-trait extensions. This controls across the comparison but is more stringent than running one 50-trait panel alone. Per-trait genome-only rates are secondary and supplied separately.','Population-level bootstrap intervals are descriptive, not multiplicity-adjusted tests of all predictive contrasts. Each population is an independent test set for one shared locked training model. Results condition on that particular pilot training sample.','The limited scenario bundles resolution, gain error, detector noise and reporter saturation. Changed locus profiles cannot be attributed to a single limitation. The ideal reporter reads local reaction events, not k directly.','The pulse uses individualized dose (5% of baseline mean V); raw pulse signals include dose effects. Sham branches match schedule and feature count but do not model handling variation or independent developmental realizations.','Parameters, geometry and genetic architecture are unchanged. This validation does not establish transfer to different architectures, domains or real organisms.','', 'Frozen definitions and checksums: sibling measurement-panel-v1.0.0 directory. Primary scripts and models are preserved. Source/protocol hashes were locked before generating validation populations.']
findings=[
'KEY FINDINGS',
'At n=1000, all three panels recover every causal locus in all 20 populations. Discovery is saturated at this sample size.',
'At n=250, baseline37 recovers k in 5/20 and mu in 17/20 populations; ideal50 recovers each in 20/20; limited50 recovers k in 11/20 and mu in 17/20. The other four loci are recovered in 20/20 by every panel.',
'The ideal joint U2V moment recovers k in 20/20 n=250 populations, while the ideal one-unit pulse field response recovers mu in 20/20 and k in 19/20. These identify concrete contributors to the panel-level improvement.',
'Joint chemistry improves prediction of k in all 20 fresh populations for both learners: +0.240 bits for regression (bootstrap interval 0.236..0.244), +0.792 for trees (0.783..0.802). Under the limited scenario gains fall to +0.036 and +0.043 bits, respectively.',
'The extension is not uniformly beneficial to fitted prediction: other loci often show small gains or losses, and the all13 extension decreases mu prediction with the locked tree model. Better marginal discovery and better joint prediction are distinct outcomes.',
'The appropriate conclusion is replicated added discovery power under the same simulated architecture, conditional on assay quality. It is not biological validation or evidence that all thirteen additions are necessary.',
'']
report[2:2]=findings
(O/'RESULTS.txt').write_text('\n'.join(report))
(O/'validation_checks.json').write_text(json.dumps(dict(populations=20,organisms=20000,primary_samples=[1000,250],golden_max_error=max(json.loads((O/'golden_validation.json').read_text()).values()),definitions_hashes_unchanged=True,analysis_hashes_unchanged=True,max_OLS_error=max(c['OLS_error'] for c in checks),all_figures_vector=True),indent=2))
print(PS.pivot(index=['n','panel'],columns='locus',values='recovered')[LOCI].to_string());print(D[(D.panel.isin(['ideal_all_raw','limited_all_raw','ideal_joint','limited_joint']))&(D.reference=='baseline37')].round(4).to_string(index=False))
# R-readable observation tables preserve the fixed schema and population labels.
for scenario in ['ideal','limited']:
 frames=[]
 for rep in range(1,21):
  z=np.load(O/'populations'/f'population_{rep:02}.npz');f=pd.DataFrame(np.c_[z['baseline'],z[scenario]],columns=BASE_NAMES+NEW_NAMES);f.insert(0,'individual_id',[f'V{rep:02}_F2_{i+1:04}' for i in range(1000)]);f.insert(0,'population',rep);frames.append(f)
 pd.concat(frames,ignore_index=True).to_csv(O/f'extended50_{scenario}_20000.csv.gz',index=False,compression='gzip')
