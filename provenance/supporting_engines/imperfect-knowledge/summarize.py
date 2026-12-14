"""Report independent outcomes of the locked imperfect-knowledge choices."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
os.environ['MPLCONFIGDIR']='work/imperfect-knowledge/mpl'
from pathlib import Path
import json,html
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import experiment as E
O=E.OUT;S=pd.read_csv(O/'selections.csv')
MODELS=E.MODELS+['assay_optimistic','uncertainty_ensemble']
NAMES=['baseline']+[E.NAMES[i] for i in E.CANDIDATES]
NONCONTROL=[n for n in NAMES[1:] if n not in ['linear_u_reflectance','optical_cv_1','shuffled_moran1','shuffled_optical_cv','shuffled_mean_blue']]
labels={'correct':'Correct model','diffusion_ratio_low':'Diffusion ratio too low','diffusion_ratio_high':'Diffusion ratio too high','saturation_mild':'Mild saturation assumed','saturation_strong':'Strong saturation assumed','simple_genetics':'Interaction or pleiotropy omitted','assay_optimistic':'Assay quality overestimated','uncertainty_ensemble':'Average ranks across wrong models','baseline':'Baseline alone','random':'Random non-control addition','retrospective_best':'Retrospective best'}
archlabels={'reference':'Original','polygenic':'Four diffusion loci','interaction':'Diffusion interaction','compensated':'Compensating b+k'}
rows=[];checks=[]
for arch in E.ARCHS:
    for rep in range(1,21):
        for n in [125,250]:
            z=np.load(O/'populations'/f'{arch}_{rep:02}_mapping_n{n}.npz');lod=z['lod'];null=z['null_maxima']
            for s,scenario in enumerate(E.SCENARIOS):
                for q in E.T.targets(arch):
                    v=lod[s,q['marker']];p=(1+(null[:,None]>=v[None]).sum(0))/1000
                    for j,name in enumerate(NAMES):rows.append(dict(architecture=arch,population=rep,n=n,scenario=scenario,**q,candidate=name,lod=v[j],p=p[j],detected=p[j]<=.05))
            nullchrom=set(range(10))-{q['marker']//100 for q in E.T.targets(arch)}
            ii=[i for i in range(1000) if i//100 in nullchrom]
            pnull=(1+(null>=lod[:,ii].max()).sum())/1000
            checks.append(dict(architecture=arch,population=rep,n=n,OLS_error=float(z['OLS_error']),null_chromosome_p=pnull,null_chromosome_any=pnull<=.05))
R=pd.DataFrame(rows);R.to_csv(O/'all_candidate_results.csv',index=False)
summ=R.groupby(['architecture','n','scenario','target','candidate']).agg(recovered=('detected','sum'),median_lod=('lod','median')).reset_index()
summ.to_csv(O/'all_candidate_summary.csv',index=False);pd.DataFrame(checks).to_csv(O/'numerical_and_null_checks.csv',index=False)
P=[];targetrows=[]
for (arch,n,scenario,target),x in R.groupby(['architecture','n','scenario','target']):
    W=x.pivot(index='population',columns='candidate',values='detected').astype(float)
    L=x.pivot(index='population',columns='candidate',values='lod')
    choices=S.query('architecture==@arch and scenario==@scenario and target==@target').set_index('model')
    oracle=choices.loc['correct','candidate'];best=summ.query('architecture==@arch and n==@n and scenario==@scenario and target==@target and candidate!="baseline"').sort_values(['recovered','median_lod'],ascending=False).iloc[0].candidate
    for model in MODELS+['baseline','random','retrospective_best']:
        if model=='baseline':candidate='baseline';v=W.baseline;lv=L.baseline
        elif model=='random':candidate='uniform 43';v=W[NONCONTROL].mean(1);lv=L[NONCONTROL].mean(1)
        else:
            candidate=best if model=='retrospective_best' else choices.loc[model,'candidate']
            v=W[candidate];lv=L[candidate]
        for rep,value in v.items():P.append(dict(architecture=arch,n=n,scenario=scenario,target=target,population=rep,model=model,candidate=candidate,recovery=value,lod=lv.loc[rep],oracle_recovery=W.loc[rep,oracle],oracle_lod=L.loc[rep,oracle]))
        targetrows.append(dict(architecture=arch,n=n,scenario=scenario,target=target,model=model,candidate=candidate,correct_candidate=oracle,recovered=float(v.sum()),correct_recovered=int(W[oracle].sum()),recovery_difference=float((v-W[oracle]).mean()),median_paired_LOD_loss=float(np.median(L[oracle]-lv)),same_choice=candidate==oracle))
P=pd.DataFrame(P);P.to_csv(O/'strategy_per_population.csv',index=False)
targets=pd.DataFrame(targetrows);targets.to_csv(O/'target_results.csv',index=False)
local=P.groupby(['architecture','n','scenario','model']).agg(recovery=('recovery','mean'),mean_LOD=('lod','mean')).reset_index();local.to_csv(O/'architecture_results.csv',index=False)
# All-architecture summaries give the four designs equal weight; the number of
# targets differs between them. Cluster bootstrap preserves paired population seeds.
V=P.groupby(['architecture','population','n','scenario','model']).agg(recovery=('recovery','mean'),lod=('lod','mean'),oracle_recovery=('oracle_recovery','mean'),oracle_lod=('oracle_lod','mean')).reset_index()
rng=np.random.default_rng(19281012);ix=rng.integers(0,20,(10000,20));pooled=[];contrasts=[]
for arch in E.ARCHS+['all_equal_weight']:
    vv=V if arch=='all_equal_weight' else V.query('architecture==@arch')
    vv=vv.groupby(['population','n','scenario','model']).mean(numeric_only=True).reset_index()
    for (n,scenario,model),v in vv.groupby(['n','scenario','model']):
        v=v.sort_values('population');rec=v.recovery.to_numpy();delta=rec-v.oracle_recovery.to_numpy();loss=v.oracle_lod.to_numpy()-v.lod.to_numpy()
        rb=rec[ix].mean(1);db=delta[ix].mean(1);lb=loss[ix].mean(1)
        pooled.append(dict(architecture=arch,n=n,scenario=scenario,model=model,recovery=rec.mean(),ci_low=np.quantile(rb,.025),ci_high=np.quantile(rb,.975)))
        contrasts.append(dict(architecture=arch,n=n,scenario=scenario,model=model,recovery_difference=delta.mean(),difference_low=np.quantile(db,.025),difference_high=np.quantile(db,.975),mean_LOD_loss=loss.mean(),LOD_loss_low=np.quantile(lb,.025),LOD_loss_high=np.quantile(lb,.975)))
pooled=pd.DataFrame(pooled);contrast=pd.DataFrame(contrasts)
pooled.to_csv(O/'recovery_summary.csv',index=False);contrast.to_csv(O/'paired_contrasts.csv',index=False)
agreement=S.merge(S.query('model=="correct"')[['architecture','scenario','target','candidate']].rename(columns={'candidate':'correct_candidate'}),on=['architecture','scenario','target'])
agreement['same_choice']=agreement.candidate==agreement.correct_candidate;agreement.to_csv(O/'choice_changes.csv',index=False)
# Baseline-only model adequacy is diagnostic, never used to reweight or select.
adequacy=[]
for arch in E.ARCHS:
    truth=np.load(O/'design'/f'{arch}_correct.npz')['measurements']
    for model in E.MODELS:
        z=np.load(O/'design'/f'{arch}_{model}.npz');y=z['measurements']
        distance=np.mean([np.mean(abs(np.sort(y[0,:,j])-np.sort(truth[0,:,j])))/truth[0,:,j].std(ddof=1) for j in E.BASELINE])
        adeq=json.loads(str(z['diagnostics']));adequacy.append(dict(architecture=arch,model=model,baseline_distribution_distance=distance,**adeq))
pd.DataFrame(adequacy).to_csv(O/'model_adequacy_diagnostics.csv',index=False)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
def save(fig,name):
    for ext in ['png','pdf','svg']:fig.savefig(O/f'{name}.{ext}',dpi=180,bbox_inches='tight')
    plt.close(fig)
display=['baseline','random',*MODELS,'retrospective_best']
fig,axes=plt.subplots(1,2,figsize=(13,6.3),sharey=True)
for ax,scenario in zip(axes,E.SCENARIOS):
    x=local.query('n==125 and scenario==@scenario').pivot(index='model',columns='architecture',values='recovery').loc[display,E.ARCHS]
    im=ax.imshow(x.to_numpy(),vmin=0,vmax=1,cmap='viridis',aspect='auto')
    for i in range(len(x)):
        for j in range(4):ax.text(j,i,f'{x.iloc[i,j]:.0%}',ha='center',va='center',fontsize=9,color='white' if x.iloc[i,j]<.5 else '#102824')
    ax.set_xticks(range(4),[archlabels[a] for a in E.ARCHS],rotation=25,ha='right');ax.set_yticks(range(len(display)),[labels[m] for m in display]);ax.set_title(scenario.title()+' extension assays')
fig.colorbar(im,ax=axes.ravel().tolist(),fraction=.025,pad=.025,label='Mean causal-locus recovery')
fig.suptitle('Selecting measurements with imperfect biological knowledge',fontsize=16,y=1.02)
fig.text(.0,-.08,'Primary test: n = 125; 20 fresh paired populations per architecture. Each target gets a separate addition to bulk U + bulk blue reflectance.\nRandom averages 43 non-control candidates. Retrospective best is chosen after validation and is an optimistic benchmark.',fontsize=9)
save(fig,'recovery_primary')
fig,axes=plt.subplots(1,2,figsize=(13,5.7),sharey=True)
models=MODELS[1:]
for ax,scenario in zip(axes,E.SCENARIOS):
    x=contrast.query('architecture=="all_equal_weight" and n==125 and scenario==@scenario').set_index('model').loc[models]
    y=np.arange(len(models));v=100*x.recovery_difference.to_numpy();lo=100*x.difference_low.to_numpy();hi=100*x.difference_high.to_numpy()
    ax.errorbar(v,y,xerr=np.maximum(np.array([v-lo,hi-v]),0),fmt='o',color='#4477AA',capsize=3)
    ax.axvline(0,color='#555555',lw=.8);ax.set_yticks(y,[labels[m] for m in models]);ax.set_title(scenario.title()+' extension assays');ax.set_xlabel('Recovery difference from correct-model choice\n(percentage points)');ax.grid(axis='x',alpha=.2)
axes[0].invert_yaxis();fig.suptitle('Which knowledge errors cost discoveries?',fontsize=16,y=1.02)
limits_x=[ax.get_xlim() for ax in axes]
for ax in axes:ax.set_xlim(min(v[0] for v in limits_x),max(v[1] for v in limits_x))
fig.text(.0,-.075,'n = 125. Four architectures weighted equally. Intervals resample the 20 paired population seeds (95% descriptive intervals).\nIntervals condition on these fixed design choices; they do not include uncertainty from a new design sample or model fitting.',fontsize=9)
save(fig,'recovery_cost')
fig,axes=plt.subplots(1,2,figsize=(13,5.7),sharey=True)
for ax,scenario in zip(axes,E.SCENARIOS):
    x=contrast.query('architecture=="all_equal_weight" and n==125 and scenario==@scenario').set_index('model').loc[models]
    y=np.arange(len(models));v=x.mean_LOD_loss.to_numpy();lo=x.LOD_loss_low.to_numpy();hi=x.LOD_loss_high.to_numpy()
    ax.errorbar(v,y,xerr=np.maximum(np.array([v-lo,hi-v]),0),fmt='o',color='#AA3377',capsize=3);ax.axvline(0,color='#555555',lw=.8)
    ax.set_yticks(y,[labels[m] for m in models]);ax.set_title(scenario.title()+' extension assays');ax.set_xlabel('Mean LOD lost relative to correct-model choice');ax.grid(axis='x',alpha=.2)
axes[0].invert_yaxis();fig.suptitle('Evidence can change before discovery rates do',fontsize=16,y=1.02)
limits_x=[ax.get_xlim() for ax in axes]
for ax in axes:ax.set_xlim(min(v[0] for v in limits_x),max(v[1] for v in limits_x))
fig.text(.0,-.055,'n = 125. Positive values indicate weaker evidence; negative values indicate stronger evidence. Same selected observations and frozen mapping test.',fontsize=9)
save(fig,'lod_cost')
# Outcome-selected examples make the limitations of the pooled primary summary
# visible. These are explanatory follow-ups, not additional prespecified tests.
cases=[('reference','limited','mu',['correct','assay_optimistic'],'Original architecture: μ\nLimited extension assays'),('interaction','ideal','Du_pair_1',['correct','saturation_strong','diffusion_ratio_low'],'Interaction: diffusion locus 1\nIdeal extension assays'),('interaction','ideal','Du_pair_2',['correct','saturation_strong','uncertainty_ensemble'],'Interaction: diffusion locus 2\nIdeal extension assays')]
colors={'correct':'#228833','assay_optimistic':'#CC6677','saturation_strong':'#AA3377','diffusion_ratio_low':'#4477AA','uncertainty_ensemble':'#CCBB44'}
fig,axes=plt.subplots(1,3,figsize=(12,4.8),sharey=True)
handles={}
for ax,(arch,scenario,target,mods,title) in zip(axes,cases):
    for m in mods:
        q=targets.query('architecture==@arch and scenario==@scenario and target==@target and model==@m').sort_values('n')
        line,=ax.plot(q.n,q.recovered/20,'o--',color=colors[m],lw=2,label=labels[m]);handles[m]=line
    ax.set_title(title);ax.set_xticks([125,250]);ax.set_xlim(105,270);ax.set_ylim(-.04,1.06);ax.set_xlabel('Mapping sample size');ax.grid(alpha=.2)
axes[0].set_ylabel('Populations recovering the locus / 20')
fig.suptitle('Pooled robustness can conceal target-specific failure',fontsize=15,y=1.04)
fig.legend(list(handles.values()),[labels[m] for m in handles],loc='lower center',bbox_to_anchor=(.5,-.18),ncol=2,frameon=False)
fig.text(.0,-.26,'Illustrative cases selected after inspecting results. Only two sample sizes were tested; dashed segments are visual guides.\nBoth sample sizes use nested samples from the same 20 populations. All results are marginal genome scans, including the interacting loci.',fontsize=9)
save(fig,'target_failures')
table=pooled.query('architecture=="all_equal_weight"').pivot(index='model',columns=['n','scenario'],values='recovery').loc[display]
table.index=[labels[m] for m in table.index]
detail=targets.query('n==125 and model in @models').copy();detail['loss_count']=detail.correct_recovered-detail.recovered
worst=detail.sort_values('loss_count',ascending=False).head(12)
lines=['IMPERFECT BIOLOGICAL KNOWLEDGE — INDEPENDENT VALIDATION','',table.to_string(float_format=lambda v:f'{v:.3f}'),'','PRIMARY PAIRED COMPARISONS',contrast.query('architecture=="all_equal_weight" and n==125').to_string(index=False),'','LARGEST PRIMARY TARGET LOSSES',worst.to_string(index=False),'','MODEL DIAGNOSTICS',pd.DataFrame(adequacy).to_string(index=False)]
(O/'RESULTS.txt').write_text('\n'.join(lines))
limits=[
 'One assumed-model counterfactual failed a positivity check before selection was locked. A documented numerical amendment retries the identical initial state at smaller time steps; no parameter draw was discarded or concentration clipped. The affected case agreed with a further step halving to 0.0014% in endpoint contrast. All biological assumptions and selection rules were unchanged.',
 'Only design knowledge is altered. All 20 fresh test populations use the original truth model; each is developed under four architectures with shared seeds. The two sample sizes use the same underlying organisms and are not independent replications.',
 'Correct-model choices use the earlier frozen design sample, now tested on new populations. All misspecifications, scores, ensemble construction and choices were locked before these new validation outcomes. Scenarios were motivated by previous work, not selected blindly.',
 'Selections remain target-specific and informed by known locus/process directions. Simple genetics omits the Du interaction or b+k pleiotropy; it does not infer unknown causal genes. Reference and polygenic simple-genetics rows are identical controls.',
 'The two diffusion errors change Dv/Du by factors 0.64 and 1.5625. The saturating assumed reaction is k U² V (1+1/K)/(1+U/K), with K=10 or 2, matching the true rate at U=1. Its initialization and activity reporter consistently use that law.',
 'Assay optimism uses ideal-assay rankings for limited true extension assays. Original37 retain their existing definitions; limited does not mean that every measurement is noisy. Reporter saturation and reaction saturation are different interventions.',
 'The ensemble averages percentile ranks over four mechanistically wrong models and excludes the correct model. It is a predeclared heuristic, not a fitted posterior, worst-case guarantee, or optimized acquisition policy.',
 'Model adequacy diagnostics describe predicted pattern prevalence and baseline trait distributions. They were not used to reject models, tune severity, or reweight the ensemble. Strongly discrepant models may be refutable from ordinary observations; these are stress tests, not claims about plausible fitted biological models.',
 'Primary n=125 and secondary n=250 scans are calibrated separately. Maxima cover the genome, 49 baseline/addition panels and both true assay scenarios. A shared conservative threshold favors nested additions over baseline alone; random additions provide a same-size comparator. This is global-null permutation calibration, not proof of strong FWER for every genetic alternative.',
 'Recovery is exact-causal-marker detection. Scores predict mean-signal ranking, not mutual information or calibrated power. LOD and discovery-rate differences can disagree because of thresholds and ceilings.',
 'Correct-model selection is a reference, not a guaranteed optimum: its finite design sample and ranking score can favor a measurement that is suboptimal for a particular sample size. A wrong-model choice can occasionally do better without making its biological assumptions correct.',
 'Intervals resample population seeds and preserve architecture pairing. They do not include repeated selection from new design samples, model-fitting uncertainty or multiplicity adjustment for all reported contrasts. Retrospective best is optimistic.',
 'All conclusions concern specified errors inside one developmental mechanism and assay model. They do not demonstrate transfer to real organisms or measurement selection without biological knowledge.'
]
style='body{font:17px/1.55 system-ui;color:#203c36;max-width:1250px;margin:40px auto;padding:0 25px}img{width:100%}table{border-collapse:collapse;font-size:13px}td,th{padding:8px;border-bottom:1px solid #ddd}a{color:#146d83}.scroll{overflow:auto}li{margin-bottom:12px}'
report='<html><meta charset="utf-8"><title>Measurement selection with imperfect knowledge</title><style>'+style+'</style><h1>Measurement selection with imperfect biological knowledge</h1><p>Can a useful addition still be selected when the design model is wrong? Target-specific selections from the frozen 50-measurement panel were locked before 20 fresh F2 populations were evaluated under each of four architectures. The baseline remains bulk U plus bulk blue reflectance. Primary sample size: 125; secondary: 250.</p><img src="recovery_primary.svg"><h2>Recovery averaged equally across architectures</h2>'+table.to_html(float_format=lambda v:f'{v:.1%}')+'<h2>Cost of imperfect knowledge</h2><img src="recovery_cost.svg"><img src="lod_cost.svg"><h2>Largest primary target losses</h2><div class="scroll">'+worst[['architecture','scenario','target','model','candidate','correct_candidate','recovered','correct_recovered']].to_html(index=False)+'</div><h2>What models assumed about the tissues</h2><div class="scroll">'+pd.DataFrame(adequacy).to_html(index=False,float_format=lambda v:f'{v:.3g}')+'</div><h2>Interpretation and limitations</h2><ul>'+''.join('<li>'+html.escape(v)+'</li>' for v in limits)+'</ul><p><a href="protocol.json">Protocol</a> · <a href="design_lock.json">Locked choices</a> · <a href="RESULTS.txt">Numeric results</a> · <a href="target_results.csv">Every target</a> · <a href="paired_contrasts.csv">Paired comparisons</a> · <a href="recovery_primary.pdf">Recovery PDF</a> · <a href="recovery_cost.pdf">Cost PDF</a> · <a href="lod_cost.pdf">LOD PDF</a></p></html>'
(O/'report.html').write_text(report)
findings=[
 'At primary n=125, selection remains useful under the tested mechanistic errors: pooled recovery is 84.4–84.8% with ideal extensions and 84.2–84.6% with limited extensions, compared with 85.9%/85.7% for the correct model and 50.1%/48.6% for a random non-control addition. These averages weight architectures equally; they are not performance guarantees for every locus.',
 'Assay optimism causes the largest pooled primary loss: limited-assay recovery falls from 85.7% to 77.8%, a 7.9-percentage-point decrease (paired descriptive 95% interval, 4.9–10.8 points lost). The losses are at μ: ideal-assay rankings choose activity mean, whereas limited-assay rankings choose the V-expression measurement. μ recovery falls from 20/20 to 8–10/20 across architectures. k-only targets retain 19–20/20 recovery under correct selection and 20/20 under optimistic selection, including one additional discovery in the original architecture. Thus the μ losses are slightly offset by a k gain; this particular failure is not a k result.',
 'The secondary n=250 comparison exposes a large target-specific failure hidden partly by low power at n=125. Under strong assumed reaction saturation, both interacting diffusion loci are assigned early U contrast. Their recovery is 2/20 and 3/20, versus 19/20 and 20/20 with the correct model’s lag-4 U spatial correlation. Across all seven targets in that interaction architecture, recovery is 75.0% versus 99.3%. More observations reveal the advantage of the better measurement; they do not erase this selection error at the tested sample sizes.',
 'Averaging ranks across four incorrect models performs close to the correct-model reference in the primary pooled comparison: 85.6%/85.5% versus 85.9%/85.7%. It is not uniformly robust. At n=250, the second interacting diffusion locus is recovered in 8/20 ideal and 9/20 limited populations, versus 20/20 under correct selection. The ensemble changes the selected measurement and still loses useful spatial information for this target.',
 'Omitting the interaction or compensating pleiotropy changes some choices and LODs but no recovery counts in these runs. This does not establish that genetic architecture is unnecessary: locus/process identities remain supplied, many selections remain identical, and the experiment does not test inference of unknown causal directions.',
 'The defensible conclusion is that useful measurement choices can survive considerable model misspecification, but robustness depends on the target, assay model and statistical-power regime. Incorrect models often retain broad guidance, while specific mistakes can select a measurement that discards a recoverable distinction. Approximate biology is sometimes sufficient for useful design; neither precise recovery nor model adequacy follows from that success.'
]
interpretation='<h2>Main findings</h2><ul>'+''.join('<li>'+html.escape(v)+'</li>' for v in findings)+'</ul><h2>Where the pooled average conceals failure</h2><img src="target_failures.svg"><p><a href="target_failures.pdf">Download target examples as vector PDF</a></p>'
report=report.replace('<h2>Recovery averaged equally across architectures</h2>',interpretation+'<h2>Recovery averaged equally across architectures</h2>')
(O/'report.html').write_text(report)
(O/'RESULTS.txt').write_text('MAIN FINDINGS\n\n'+'\n\n'.join(findings)+'\n\n'+'\n'.join(lines))
audit=json.loads((O/'audit.json').read_text())
checks_html='<h2>Validation checks</h2><p>All '+str(audit['architecture_populations'])+' architecture-population runs and '+str(audit['calibrated_scans'])+' calibrated scans passed completeness and frozen-input checks. This represents 20,000 developments and 20 paired population seeds. The maximum discrepancy between the fast LOD calculation and direct regression was '+f"{audit['max_direct_regression_LOD_error']:.2g}"+'. Independent-genome null trials produced '+str(audit['global_null_positive_populations'])+' discoveries in 20 trials; this is a coarse diagnostic, not a precise estimate of the false-positive rate.</p>'
report=report.replace('<h2>Interpretation and limitations</h2>',checks_html+'<h2>Interpretation and limitations</h2>')
(O/'report.html').write_text(report)
(O/'README.txt').write_text('Start with report.html. Design choices and protocol are frozen separately from validation. Reproduce using code/experiment.py design, code/experiment.py validate, code/null_check.py, code/audit.py, code/summarize.py; run code/checks.py for the assumed-solver numerical checks. Dependencies: NumPy, pandas, Pillow, matplotlib, C compiler, and the frozen source files under assay-transfer and measurement-panel-v1.0.0. Source hashes are in protocol.json. No original R package or measurement definitions were edited.\n')
print(table.to_string(float_format=lambda v:f'{v:.3f}'))
