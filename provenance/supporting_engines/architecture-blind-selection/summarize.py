"""Analyze locked shared panels; no outcome feeds back into selection."""
import os
os.environ['MPLCONFIGDIR']='work/architecture-blind-selection/mpl'
import json,html
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import study as S
O=S.OUT;S.verify();AA=S.architectures();rows=[];checks=[];diagnostics=[]
for a in AA:
 spec=S.panel_specs(a['name'])
 for rep,seed in enumerate(S.VAL_SEEDS,1):
  data=np.load(O/'populations'/f"{a['name']}_{rep:02}.npz");assert int(data['seed'])==seed;assert data['measurements'].shape==(2,250,50) and np.isfinite(data['measurements']).all()
  diagnostics.append(dict(architecture=a['name'],family=a['family'],population=rep,**json.loads(str(data['diagnostics']))))
  nullmarkers=[j for j in range(1000) if j//100 not in {m//100 for m in a['markers']}]
  for n in [125,250]:
   z=np.load(O/'populations'/f"{a['name']}_{rep:02}_mapping_n{n}.npz");lods=z['lod'];nulls=z['null_maxima'];assert np.isfinite(lods).all() and nulls.shape==(999,4)
   checks.append(dict(architecture=a['name'],population=rep,n=n,OLS_error=float(z['OLS_error'])))
   for j,q in enumerate(spec):
    null=nulls[:,S.BUDGETS.index(q['budget'])]
    for target,marker in enumerate(a['markers']):
     lod=float(lods[marker,j]);p=(1+(null>=lod).sum())/1000
     globalp=(1+(nulls.max(1)>=lod).sum())/1000
     rows.append(dict(architecture=a['name'],family=a['family'],draw=a['draw'],population=rep,n=n,scenario=q['scenario'],budget=q['budget'],method=q['method'],locus=target+1,marker=marker,lod=lod,p=p,detected=p<=.05,global_detected=globalp<=.05))
R=pd.DataFrame(rows);R.to_csv(O/'locus_results.csv',index=False)
# Average across the ten fixed random chains, then loci; this is an empirical
# random-panel benchmark, not an exhaustive average over every possible panel.
R['strategy']=R.method.where(~R.method.str.startswith('random_'),'random')
P=R.groupby(['architecture','family','draw','population','n','scenario','budget','strategy']).agg(recovery=('detected','mean'),global_recovery=('global_detected','mean'),mean_LOD=('lod','mean')).reset_index();P.to_csv(O/'population_results.csv',index=False)
A=P.groupby(['architecture','family','draw','n','scenario','budget','strategy']).mean(numeric_only=True).reset_index();A.to_csv(O/'architecture_results.csv',index=False)
F=P.groupby(['family','n','scenario','budget','strategy']).recovery.mean().reset_index();F.to_csv(O/'family_results.csv',index=False)
rng=np.random.default_rng(2028101890);ix=rng.integers(0,10,(10000,10));summ=[]
for (n,scenario,budget,strategy),x in P.groupby(['n','scenario','budget','strategy']):
 v=x.groupby('population').recovery.mean().sort_index().to_numpy();bs=v[ix].mean(1)
 summ.append(dict(n=n,scenario=scenario,budget=budget,strategy=strategy,recovery=v.mean(),ci_low=np.quantile(bs,.025),ci_high=np.quantile(bs,.975)))
V=pd.DataFrame(summ);V.to_csv(O/'recovery_summary.csv',index=False)
D=[]
for (n,scenario,budget),x in P.query('budget>0').groupby(['n','scenario','budget']):
 w=x.pivot(index=['architecture','population'],columns='strategy',values='recovery')
 for ref in ['random','informed']:
  for method in ['blind_broad','blind_narrow']:
   v=(w[method]-w[ref]).groupby('population').mean().sort_index().to_numpy();bs=v[ix].mean(1)
   D.append(dict(n=n,scenario=scenario,budget=budget,strategy=method,reference=ref,difference=v.mean(),ci_low=np.quantile(bs,.025),ci_high=np.quantile(bs,.975)))
pd.DataFrame(D).to_csv(O/'paired_differences.csv',index=False)
# Full target-level recovery counts, preserving each architecture's fresh loci.
R.groupby(['architecture','family','n','scenario','budget','strategy','locus','marker']).agg(recovery=('detected','mean'),median_LOD=('lod','median')).reset_index().to_csv(O/'target_summary.csv',index=False)
pd.DataFrame(diagnostics).to_csv(O/'development_diagnostics.csv',index=False)
pd.DataFrame(checks).to_csv(O/'mapping_checks.csv',index=False)
lock=json.loads((O/'blind_lock.json').read_text());informed=json.loads((O/'informed_lock.json').read_text())
assert lock['protocol_sha256']==S.digest(O/'protocol.json') and informed['blind_lock_sha256']==S.digest(O/'blind_lock.json')
assert json.loads((O/'architectures.json').read_text())['blind_lock_sha256']==S.digest(O/'blind_lock.json')
for name,h in lock['design_hashes'].items():assert S.digest(O/'design'/name)==h
for name,h in informed['design_hashes'].items():assert S.digest(O/'informed'/name)==h
panelrows=[dict(prior=c['prior'],scenario=c['scenario'],budget=c['budget'],measurements=' + '.join(c['measurements']),cv_score=c['cv_score']) for c in lock['choices']]
pd.DataFrame(panelrows).to_csv(O/'selected_panels.csv',index=False)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
labels={'blind_broad':'Blind: broader biological range','blind_narrow':'Blind: narrower biological range','informed':'Genetically informed, shared panel','random':'Random shared panel','baseline':'Baseline alone'}
colors={'blind_broad':'#4477AA','blind_narrow':'#66CCEE','informed':'#AA3377','random':'#888888'}
def save(fig,name):
 for ext in ['png','pdf','svg']:fig.savefig(O/f'{name}.{ext}',bbox_inches='tight',dpi=180)
 plt.close(fig)
for n in [250,125]:
 fig,axes=plt.subplots(1,2,figsize=(11,4.5),sharey=True)
 for ax,scenario in zip(axes,S.SCENARIOS):
  baseline=V.query('n==@n and scenario==@scenario and budget==0').iloc[0]
  for method in colors:
   d=V.query('n==@n and scenario==@scenario and strategy==@method').sort_values('budget')
   xs=np.r_[0,d.budget];ys=np.r_[baseline.recovery,d.recovery];lo=np.r_[baseline.ci_low,d.ci_low];hi=np.r_[baseline.ci_high,d.ci_high]
   ax.plot(xs,ys,'o-',color=colors[method],label=labels[method]);ax.fill_between(xs,lo,hi,color=colors[method],alpha=.10)
  ax.set_title(scenario.title()+' extension assays');ax.set_xticks(S.BUDGETS);ax.set_ylim(0,1.02);ax.set_xlabel('Measurements added to bulk U + bulk blue');ax.grid(alpha=.2)
 axes[0].set_ylabel('Mean causal-locus recovery');fig.suptitle(f'Can architecture-blind measurement selection transfer?  n = {n}',fontsize=15,y=1.03)
 axes[1].legend(loc='lower right',fontsize=9);fig.text(.02,-.12,'8 new architectures × 10 populations. One shared panel per strategy; informed panels know the architecture.\nBands resample population seeds, conditional on these eight architectures. Budgets are calibrated separately.\nThe two blind-selection curves coincide under ideal assays because both priors select the same panels.',fontsize=9)
 save(fig,f'recovery_n{n}')
fig,axes=plt.subplots(1,2,figsize=(11,4),sharey=True)
methods=['baseline','random','blind_broad','blind_narrow','informed']
for ax,scenario in zip(axes,S.SCENARIOS):
 q=F.query('n==250 and scenario==@scenario and (budget==2 or budget==0)');w=q.pivot(index='family',columns='strategy',values='recovery').loc[S.FAMILIES,methods]
 im=ax.imshow(w,vmin=0,vmax=1,cmap='viridis',aspect='auto')
 for i in range(4):
  for j in range(5):ax.text(j,i,f'{w.iloc[i,j]:.0%}',ha='center',va='center',color='white' if w.iloc[i,j]<.5 else '#17382F')
 ax.set_xticks(range(5),['Baseline','Random','Blind, broad','Blind, narrow','Informed'],rotation=30,ha='right');ax.set_yticks(range(4),['Independent effects','Dense pleiotropy','Sparse + dominance','Mixed interaction']);ax.set_title(scenario.title()+' extension assays')
fig.colorbar(im,ax=axes.ravel().tolist(),fraction=.03,pad=.03,label='Causal-locus recovery');fig.suptitle('Primary comparison: n = 250, two added measurements',y=1.04,fontsize=15)
fig.text(.0,-.23,'Two newly generated architectures per family, ten populations each. Baseline is calibrated in its own budget-zero family.\nAll genetic scans fit marginal additive and dominance effects; no genome-wide interaction search is included.',fontsize=9);save(fig,'family_recovery')
# Design-stage prediction, explicitly not an independent test-set estimate.
C=pd.read_json(O/'parameter_prediction_scores.json');fig,axes=plt.subplots(1,2,figsize=(10,4),sharey=True)
for ax,scenario in zip(axes,S.SCENARIOS):
 x=C.query('prior=="broad" and scenario==@scenario and budget in [0,1,2,4]').sort_values('budget');values=np.stack(x.per_parameter).T
 im=ax.imshow(values,vmin=0,vmax=1,cmap='viridis',aspect='auto')
 for i in range(6):
  for j in range(4):ax.text(j,i,f'{values[i,j]:.2f}',ha='center',va='center',color='white' if values[i,j]<.5 else '#17382F')
 ax.set_yticks(range(6),['a','b','k','μ','Du','Dv']);ax.set_xticks(range(4),[0,1,2,4]);ax.set_xlabel('Added measurements');ax.set_title(scenario.title()+' extension assays')
fig.colorbar(im,ax=axes.ravel().tolist(),fraction=.03,pad=.03,label='Cross-validated prediction score');fig.suptitle('What the blind selector tries to preserve',y=1.03,fontsize=15)
fig.text(.0,-.10,'Broader prior. Grouped cross-validation used to choose panels; scores are selection-stage estimates, not independent validation.\nEach parameter is standardized equally. This quadratic prediction score is not mutual information or QTL power.',fontsize=9);save(fig,'design_prediction')
null=pd.read_csv(O/'null_audit.csv');audit=dict(architecture_populations=80,developments=20000,genome_scans=160,max_direct_LOD_error=max(c['OLS_error'] for c in checks),null_false_positive_populations_by_budget={str(k):int(v) for k,v in null.groupby('budget').false_positive.sum().items()},null_trials_per_budget=20,all_frozen_hashes_passed=True)
S.dump(O/'audit.json',audit)
primary=V.query('n==250 and (budget==2 or budget==0)').pivot(index='strategy',columns='scenario',values='recovery').loc[methods]
print('PRIMARY COMPARISON');print(primary.to_string(float_format=lambda v:f'{v:.4f}'))
print('SELECTED PANELS');print(pd.DataFrame(panelrows).to_string(index=False))
text='ARCHITECTURE-BLIND SHARED-PANEL SELECTION\n\nPrimary n=250, baseline plus two measurements\n'+primary.to_string()+'\n\n'+pd.DataFrame(panelrows).to_string(index=False)+'\n\n'+pd.DataFrame(D).to_string(index=False)+'\n\n'+json.dumps(audit,indent=2)
(O/'RESULTS.txt').write_text(text)
limits=[
 'Blind selection uses no genomes, causal markers, genetic effect sizes, interactions or pleiotropic assignments. It does assume the six-parameter developmental mechanism, its nominal parameter values, assay definitions and nuisance model. The two parameter ranges are biological priors.',
 'The blind choices and random panels were locked before architecture instances were generated. The eight instances follow four prespecified architecture families, with two draws per family. These families were motivated by previous work; they are not an exhaustive or model-independent sample of biology.',
 'Each architecture has six causal markers on distinct chromosomes. Their parameter effects and locations are new. Per-parameter genetic log SDs vary from 0.025 to 0.20; mixed interaction allocates half of that theoretical variance to additive effects and half to disjoint-pair products. Sparse dominance allocates 75% to additive and 25% to centered dominance effects.',
 'Every method selects a shared panel used for all causal loci. The informed reference knows each test architecture, but selects using separate design simulations before test populations. Its signal score and greedy search are not guaranteed to maximize validation discovery. It is not the previous per-target selector.',
 'The blind and informed procedures optimize different objectives and use different design simulations. Their difference is a comparison of selection strategies at equal measurement count, not an isolated causal estimate of the value of knowing the genetics. The primary architecture-blind transfer comparison is against random shared panels.',
 'Blind selection maximizes the average cross-validated quadratic prediction score for six equally standardized latent log-parameters. Repeated developments of one state stay within a fold. Scores are used for selection, so their reported values are not unbiased post-selection test estimates. Greedy forward search can miss combinations requiring multiple individually weak additions.',
 'The broader log-uniform prior is ±0.4 around nominal values and the narrower prior ±0.2. Genetic architectures can generate some states outside either range. Noise is repeated during design; no noiseless parameter readouts or genotype labels are included among candidate measurements.',
 'All 50 measurements are generated. Selection excludes five explicit redundant/control candidates, leaving 43 possible additions to the two baseline measurements. Measurement count is not assay acquisition cost. Ideal/limited changes only the 13 extensions; the original37 retain their frozen definitions.',
 'The original U/V expression measurements are relative production-driver readouts, not expression measurements of a supplied causal marker. They directly track realized production parameters, including environmental variation, under the frozen assay definition. Their availability is substantial biological/assay knowledge even though no causal gene is supplied to selection.',
 'Random performance averages ten prespecified nested panel chains, not every possible panel. Confidence bands condition on these random draws and selected panels.',
 'Mapping uses an additive-plus-dominance marginal joint-trait scan. It does not search pairwise interactions, and a missed interacting locus need not imply that its information was absent from the panel.',
 'Each measurement budget uses its own 999-permutation maximum across all panels of that size, both scenarios and 1000 markers. Budgets and sample sizes are separate testing families, with n250/two additions/broad prior primary. Thus adding observations need not increase recovery once calibration changes. A cross-budget-global result is also saved.',
 'Intervals resample the ten paired population seeds, conditional on these eight architectures. They do not quantify uncertainty across all possible architectures or repeated panel selection. The two architecture instances per family are a pilot, not broad generalization evidence.',
 'n125 is a nested subset of each n250 population. All strategies are compared on the same individuals. Recovery is detection at the exact causal marker, not successful fine mapping or unique identification of a causal gene.',
 'Numerical identities and an independent-genome global-null audit are checked. Twenty null trials provide only coarse calibration evidence; the permutation test is not a proof of strong family-wise error control under arbitrary genetic alternatives.'
 ,'Per-panel matrix products were accelerated after selection was locked. The original study code and locks remain unchanged. The compiled calculation agreed with the original across complete 999-permutation scans at both sample sizes (maximum LOD discrepancy below 1e-12); see execution_amendment.json and acceleration_checks.json.'
]
style='body{font:17px/1.55 system-ui;color:#203c36;max-width:1200px;margin:40px auto;padding:0 24px}img{width:100%}table{border-collapse:collapse;font-size:14px}td,th{border-bottom:1px solid #ddd;padding:8px}.scroll{overflow:auto}li{margin-bottom:12px}a{color:#146d83}'
report='<html><meta charset="utf-8"><title>Architecture-blind measurement selection</title><style>'+style+'</style><h1>Can biological observability guide genetic discovery?</h1><p>One shared panel, selected without causal genetic information, tested on eight newly generated architectures and 20,000 developments. The blind selector receives biological parameter variation; genetic ground truth is reserved for the informed comparison and recovery scoring.</p><img src="recovery_n250.svg"><h2>Primary comparison: two added measurements, n = 250</h2>'+primary.rename(index=labels).to_html(float_format=lambda v:f'{v:.1%}')+'<!-- FINDINGS --><h2>Recovery by genetic architecture</h2><img src="family_recovery.svg"><h2>The selected measurements</h2><div class="scroll">'+pd.DataFrame(panelrows).to_html(index=False,float_format=lambda v:f'{v:.3f}')+'</div><img src="design_prediction.svg"><h2>Secondary sample size</h2><img src="recovery_n125.svg"><h2>Checks and interpretation boundaries</h2><pre>'+html.escape(json.dumps(audit,indent=2))+'</pre><ul>'+''.join('<li>'+html.escape(v)+'</li>' for v in limits)+'</ul><p><a href="protocol.json">Protocol</a> · <a href="blind_lock.json">Blind selection lock</a> · <a href="architectures.json">Hidden architecture instances</a> · <a href="selected_panels.csv">Selected panels</a> · <a href="recovery_summary.csv">Recovery results</a> · <a href="paired_differences.csv">Paired comparisons</a> · <a href="recovery_n250.pdf">Recovery PDF</a> · <a href="family_recovery.pdf">Architecture PDF</a></p></html>'
(O/'report.html').write_text(report)
findings=[
 'Selection without causal genetic information improved discovery in the prespecified primary comparison. With two added measurements and n=250, the broader-prior blind panel recovered 88.3% of causal loci under ideal extension assays and 87.7% under limited extensions, versus 78.8% and 78.5% for the random-panel benchmark. Paired gains were 9.5 percentage points (descriptive 95% interval 8.1–10.8) and 9.2 points (8.2–10.2). Baseline-only recovery was 72.5%; its separate calibration makes the same-size random comparison the cleaner selection benchmark.',
 'The primary panel adds U expression and the U response one time unit after a V pulse to bulk U and bulk blue reflectance. It was selected from variation in the six biological parameters, with no genomes, causal marker positions, genetic effects or architectures supplied. With four additions, it also includes V expression and lag-1 U spatial correlation; recovery rises to 95.8% ideal and 95.4% limited, versus 86.5% and 85.4% for random panels of that size.',
 'The genetically informed shared-panel reference recovered 86.9% ideal and 88.1% limited at the primary budget. The broader-prior blind strategy was therefore similar in pooled performance, but this is not an equivalence or noninferiority test, nor evidence that knowing genetics cannot help. The procedures optimize different objectives, and neither is guaranteed to choose the best discovery panel. In the mixed-interaction family, the informed reference recovered 90.0%/91.7%, compared with 85.0%/82.5% for broad-prior blind selection.',
 'Prior sensitivity is substantive. Under ideal assays the two priors select identical panels. Under limited assays, the narrower prior selects mean V plus V expression at budget two, yielding 91.0% pooled recovery. Nevertheless, in the second independent-effects architecture its a locus is recovered in 0/10 populations, versus 10/10 with the broader-prior panel. A locus affecting a and Dv in the first sparse/dominance architecture likewise falls from 10/10 to 0/10. The narrower prior performs better on average while preserving different genetic distinctions; it is not a universally better choice.',
 'The transfer benefit persists at the smaller secondary sample size. At n=125 and two additions, the broader-prior panel recovered 75.8% ideal and 74.8% limited, versus 60.5% and 60.2% for random panels. These are nested samples from the n=250 populations, not an independent second study.',
 'The supported biological claim is that measurements chosen to distinguish plausible changes in developmental parameters can improve subsequent genetic discovery without specifying the causal genes or their effects. The boundary is equally important: the model, parameterization, assay definitions and available production-driver readouts remain known. The pilot covers eight architecture instances in one developmental system, and neither high average recovery nor high parameter-prediction accuracy establishes sufficiency for every genetic effect.'
]
example_rows=[]
cases=[('independent_2',6,'Independent effects, draw 2: a locus'),('sparse_dominance_1',6,'Sparse + dominance, draw 1: a/Dv locus'),('mixed_interaction_1',2,'Mixed interaction, draw 1: locus 2')]
for arch,locus,label in cases:
 x=R.query('architecture==@arch and locus==@locus and n==250 and budget==2 and scenario=="limited"')
 w=x.groupby('strategy').detected.mean()
 example_rows.append({'Illustrative target':label,'Blind, broad':f'{int(round(w.blind_broad*10))}/10','Blind, narrow':f'{int(round(w.blind_narrow*10))}/10','Informed':f'{int(round(w.informed*10))}/10'})
examples=pd.DataFrame(example_rows);examples.to_csv(O/'illustrative_target_tradeoffs.csv',index=False)
synthesis='<h2>Main findings</h2><ul>'+''.join('<li>'+html.escape(v)+'</li>' for v in findings)+'</ul><h2>Different panels preserve different loci</h2><p>Illustrative targets selected after reviewing results; limited extension assays, two additions, n=250. Counts are populations recovering the exact causal marker.</p>'+examples.to_html(index=False)
report=report.replace('<!-- FINDINGS -->',synthesis);(O/'report.html').write_text(report)
(O/'RESULTS.txt').write_text('MAIN FINDINGS\n\n'+'\n\n'.join(findings)+'\n\n'+text)
(O/'README.txt').write_text('Start with report.html. Selection inputs and choices are frozen separately from genetic architecture generation and validation. Run code/study.py stages initialize, design, informed, validate in that order; then code/null_audit.py and code/summarize.py. code/checks.py performs numerical checks. Existing locks intentionally prevent rerunning design in place. Dependencies: NumPy, pandas, Pillow, matplotlib, a C compiler, and frozen modules in the sibling outputs directories recorded by protocol.json. Original R package, equations and measurement definitions are unchanged.\n')
