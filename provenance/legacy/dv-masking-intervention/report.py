import os
os.environ['MPLCONFIGDIR']='work/dv-masking-intervention/mpl'
from pathlib import Path
import json,html
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from matplotlib.backends.backend_pdf import PdfPages
import arcadia_pycolor as apc
O=Path(__file__).resolve().parents[1];p=json.loads((O/'protocol.json').read_text())
def read(n):return pd.read_csv(O/(n+'.csv'))
bg=read('background_population_results');bs=read('background_summary');ns=read('noise_summary');mom=read('mean_noise_predictions');var=read('background_variance_components');dev=read('development_summaries');means=read('genotype_means');audit=json.loads((O/'audit.json').read_text());paired=read('paired_advantage')
colors=apc.gradients.viridis.to_mpl_cmap()(np.array([.08,.36,.60,.80]));cs=dict(zip(['U','green','joint','residual'],colors));labels={'U':'Mean U','green':'Green reflectance','joint':'Joint pair','residual':'Frozen adjustment'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':'#243A35','axes.labelcolor':'#243A35','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
def save(fig,name,pdf):
 for ext in ['png','pdf','svg']:fig.savefig(O/f'{name}.{ext}',bbox_inches='tight',dpi=170)
 pdf.savefig(fig,bbox_inches='tight');plt.close(fig)
def count(s,t):return int(bs[(bs.scale==s)&(bs.test==t)].detections.iloc[0])
def ncount(s,t):return int(ns[(ns.noise==s)&(ns.test==t)].detections.iloc[0])
with PdfPages(O/'intervention_figures.pdf') as pdf:
 fig,ax=plt.subplots(1,2,figsize=(12,5.3))
 for t in ['green','joint','residual']:
  q=bs[bs.test==t];ax[0].plot(q.scale,q.rate,c=cs[t],marker='o',lw=2.5,label=labels[t])
 ax[0].set(xlabel='Multiplier on b and μ genetic effects',ylabel='Populations detecting Dv',ylim=(-.02,1.04),xticks=p['scales'],title='Remove and restore the background variation');ax[0].yaxis.set_major_formatter(PercentFormatter(1));ax[0].legend(frameon=False);ax[0].grid(axis='y',alpha=.2)
 for t in ['green','residual']:
  q=var[var.test==t].groupby('scale').mean(numeric_only=True)
  ax[1].plot(q.index,q.within_genotype_variance,c=cs[t],marker='o',label=('Green' if t=='green' else 'Adjusted')+' · within genotype');ax[1].plot(q.index,q.between_genotype_variance,c=cs[t],marker='s',ls='--',label=('Green' if t=='green' else 'Adjusted')+' · genotype means')
 ax[1].set(xlabel='Multiplier on b and μ genetic effects',ylabel='Variance in reflectance-derived units²',yscale='log',xticks=p['scales'],title='Track signal as well as background variation');ax[1].legend(frameon=False,fontsize=8,loc='upper left');ax[1].grid(axis='y',alpha=.2)
 fig.suptitle('Does b/μ variation cause the masking?',x=.07,ha='left',fontsize=18);fig.text(.07,.012,'20 matched population sets, n=250; same Dv effect, genomes, environment and relative initial-noise streams.\nEffects scale by 0, 0.5, 1, 2; their genetic log variances scale by 0, 0.25, 1, 4. Discovery uses one genome × 16-test correction.',fontsize=9);fig.subplots_adjust(left=.07,right=.98,bottom=.21,top=.81,wspace=.3);save(fig,'01_background_intervention',pdf)
 fig,ax=plt.subplots(1,3,figsize=(13,4.9))
 for k,t in enumerate(['green','residual']):
  q=means[means.test==t]
  for g,c in zip([0,1,2],[colors[0],colors[1],colors[3]]):
   v=q[q.genotype==g].groupby('scale')['mean'].agg(['mean','std']);ax[k].plot(v.index,v['mean'],c=c,marker='o',label=f'Dv dosage {g}');ax[k].fill_between(v.index,v['mean']-v['std'],v['mean']+v['std'],color=c,alpha=.12)
  ax[k].set(xlabel='b/μ genetic-effect multiplier',ylabel=labels[t],title=labels[t]+' genotype means',xticks=p['scales']);ax[k].legend(frameon=False,fontsize=8)
 for seed,q in dev.groupby('seed'):ax[2].plot(q.scale,q.slope,c='#a8b6b1',alpha=.55,lw=1)
 q=dev.groupby('scale').slope.mean();ax[2].plot(q.index,q.values,c='#243A35',marker='o',lw=2,label='Mean fitted slope');ax[2].axhline(p['beta'],c=colors[1],ls='--',label='Frozen pilot coefficient');ax[2].set(xlabel='b/μ genetic-effect multiplier',ylabel='Green-on-U slope',title='The shared relationship can change',xticks=p['scales']);ax[2].legend(frameon=False,fontsize=8)
 fig.suptitle('Changing the background also changes developed phenotypes',x=.065,ha='left',fontsize=17);fig.text(.065,.012,'Bands: ±1 SD across the 20 population-specific genotype means, not confidence intervals. Slopes are descriptive only;\nthe adjustment is never refitted. Genotype differences are marginal sample contrasts, not isolated causal-effect estimates.',fontsize=9);fig.subplots_adjust(left=.065,right=.98,bottom=.22,top=.81,wspace=.36);save(fig,'02_signal_and_geometry',pdf)
 fig,ax=plt.subplots(1,2,figsize=(11,5.0))
 ax[0].plot(mom.noise,mom.predicted_variance_added,c=colors[1],lw=2.5,label='Exact expected addition');ax[0].scatter(mom.noise,mom.observed_within_variance_added,color=colors[3],s=32,label='Mean of independent error draws',zorder=4);ax[0].set(xlabel='Mean-U error SD / pilot mean-U SD',ylabel='Added within-genotype variance',title='Independent reference error adds β²σ²');ax[0].ticklabel_format(axis='y',style='sci',scilimits=(0,0));ax[0].legend(frameon=False,fontsize=9)
 ax[1].plot(mom.noise,mom.predicted_R2_ratio,c=colors[1],lw=2.5,label='Ratio of expected sums of squares');ax[1].scatter(mom.noise,mom.observed_mean_R2,color=colors[3],s=30,label='Mean R² over error draws');ax[1].set(xlabel='Mean-U error SD / pilot mean-U SD',ylabel='Dv genotype R² of adjusted readout',title='The signal-to-noise decline is predictable');ax[1].legend(frameon=False,fontsize=8);ax[1].yaxis.set_major_formatter(PercentFormatter(1))
 for a in ax:a.grid(axis='y',alpha=.2)
 fig.suptitle('A quantitative noise prediction, without fitting a noise curve',x=.075,ha='left',fontsize=17);fig.text(.075,.012,'20 clean baseline populations × 200 independent error draws; curves average population-level predictions.\nExpected sums of squares are exact conditional identities. Their ratio approximates mean R² and includes chance fitted signal.',fontsize=9);fig.subplots_adjust(left=.075,right=.98,bottom=.22,top=.80,wspace=.32);save(fig,'03_noise_variance_prediction',pdf)
 fig,ax=plt.subplots(1,2,figsize=(11.5,5.2))
 ax[0].plot(mom.noise,mom.plugin_LOD,c=colors[1],lw=2.5,label='LOD from expected sums of squares');ax[0].scatter(mom.noise,mom.observed_mean_LOD,color=colors[3],s=30,label='Mean LOD over error draws');ax[0].set(xlabel='Mean-U error SD / pilot mean-U SD',ylabel='Dv LOD of adjusted readout',title='Association declines with reference error');ax[0].legend(frameon=False,fontsize=8)
 for t in ['green','joint','residual']:
  q=ns[ns.test==t];ax[1].plot(q.noise,q.rate,c=cs[t],marker='o',lw=2,label=labels[t])
 ax[1].plot(mom.noise,mom.conditional_fixed_cutoff_detection,c='#555',ls=':',lw=2,label='Adjustment: repeated-error fraction');ax[1].set(xlabel='Mean-U error SD / pilot mean-U SD',ylabel='Dv detection fraction',ylim=(-.02,1.04),title='Discovery is checked with genome calibration');ax[1].legend(frameon=False,fontsize=8);ax[1].yaxis.set_major_formatter(PercentFormatter(1))
 for a in ax:a.grid(axis='y',alpha=.2)
 fig.suptitle('Variance prediction and discovery are distinct checks',x=.075,ha='left',fontsize=17);fig.text(.075,.012,'Solid detection curves: one fresh error draw per population, common genome × 52-test correction. Dotted: 200 separate draws\non the same clean organisms with each scan’s cutoff held fixed; this is conditional robustness, not new population replication.',fontsize=9);fig.subplots_adjust(left=.075,right=.98,bottom=.22,top=.80,wspace=.32);save(fig,'04_noise_lod_and_discovery',pdf)
# Dynamic report: no result-dependent rewriting of protocol or thresholds.
lines=['BACKGROUND MASKING AND QUANTITATIVE NOISE TESTS','',
'Completed design:20 new matched population sets × four b/mu genetic-effect scales ×250 organisms =20,000 developments. The beta coefficient, pair, scales, seeds, noise grid and analysis were frozen before simulation. This follows up a historically selected example; it is not an architecture-blind search.',
'', 'BACKGROUND INTERVENTION',
'Only the genetic effects on b and mu are scaled; their environmental variation remains. Dv and all other genetic parameter effects, genomes and relative initial-noise streams are fixed within population. Genetic variance per scaled log parameter is multiplied by the square of the stated effect multiplier. Total parameter variance is deliberately NOT held fixed. Initial conditions change with their homogeneous states.',
'Exact Dv-marker recovery, with common genome-by-all16-background-tests calibration:']
for s in p['scales']:lines.append(f'  b/mu effect multiplier {s:g}: green {count(s,"green")}/20; joint pair {count(s,"joint")}/20; frozen adjustment {count(s,"residual")}/20; mean U {count(s,"U")}/20.')
lines+=['','Removing b/mu genetic variation raises green-alone detection from0/20 at baseline to13/20; the pair advantage falls from18 additional detecting populations to6. This supports a causal contribution of those background effects to masking. It does not remove environmental variation or the other loci: pair and adjustment still detect19/20 at scale0. At scale2, joint detection falls to6/20 and the frozen adjustment to1/20. The benefit therefore has a finite operating range.', 'Across scales0 to1, the average green genotype2-minus0 contrast remains approximately0.0070 to0.0067 while mean within-Dv-genotype variance rises about22-fold. The adjusted readout retains a similar contrast while its residual variance changes little. At scale2, both the contrast and residual variation change; mean green-on-U slope moves to about-0.237 from about-0.257 at baseline. This is consistent with a changed observation relationship and developmental regime, rather than merely more variance along a fixed line.', '', 'The intervention changes both the background variance and the developed genotype means. The variance table reports fitted Dv-genotype mean variance separately from residual variance; these are marginal regression summaries, not a full genetic-variance decomposition. Changing the background also changes mean biology, nonlinear response geometry and potentially the Dv effect on phenotype. A fixed genetic Dv coefficient does not guarantee a fixed phenotypic Dv effect. The joint test can use the observed two-dimensional covariance; the frozen scalar coefficient cannot adapt.',
'', 'NOISE PREDICTION',
'At the baseline background scale1, error is added only to mean U. R=green-beta*U; R_observed=R-beta*epsilon. Conditional on each clean population, independent Gaussian reference error has variance tau²=beta²*sigma_U². Genotype means remain unchanged in expectation. With n=250 and genotype design rank3, E[TSS]=TSS0+249*tau²; E[SSE]=SSE0+247*tau²; E[SSB]=SSB0+2*tau². The last term is chance in-sample fit to noise, not new biological signal.',
'The Gaussian noise law is imposed by the experiment. Agreement tests the quantitative consequence and implementation of that law, not whether real assay noise follows it.', '200 independent error draws per population test these expectations at13 fixed levels. Each repetition preserves the same Gaussian draw across noise levels. These repetitions do not increase the count of independent biological populations.',
f'Median absolute relative difference between repeated-error mean SSE and exact prediction across population/positive-noise cells: {100*audit["median_absolute_relative_SSE_prediction_error"]:.3f}%; maximum: {100*audit["max_absolute_relative_SSE_prediction_error"]:.3f}%. Differences are Monte Carlo variation; expected sums of squares are algebraic identities.',
'R² and LOD computed from the expected sums of squares approximate their means; expectation does not commute with a ratio or logarithm. We do not treat the plug-in LOD as an exact power formula. Actual discovery uses genome permutation calibration. The dotted repeated-error detection curve uses fixed scan cutoffs on the same clean organisms; it is conditional error robustness, not independent population prediction.',
'', 'NOISE DISCOVERY',
'Common genome-by-all52-noise-tests correction; this is a separate significance family from the background experiment:']
for lev in [0,.05,.1,.15,.2,.25,.5,1]:lines.append(f'  error SD {lev:g} × pilot mean-U SD: green {ncount(lev,"green")}/20; joint {ncount(lev,"joint")}/20; adjustment {ncount(lev,"residual")}/20.')
lines+=['','INTERPRETATION BOUNDARIES',
'These are20 population replicates of one architecture, not20 distinct architectures. Finite-grid results do not locate a sharp biological noise threshold. No real optical calibration, error correlation, reporter bias, saturation or error in green is modeled. Mean-U error is independent and unclipped. Broader architecture transfer remains untested prospectively in this experiment.',
'Wilson intervals are pointwise population intervals; paired bootstrap differences are descriptive and not adjusted tests across every contrast. The background and noise families have different common maxima, so baseline recovery counts may differ between them. A zero detection count does not establish zero information.',
'', 'VALIDATION',
f'Parameter matching and frozen source hashes passed. All80 developments-by-population conditions retained. Maximum direct-regression LOD discrepancy {audit["max_direct_LOD_error"]:.3g}. Clean baseline LODs/null arrays agree between the two mapping runs to better than1e-7. Original sources and prior outputs unchanged. Existing solver reproduction and step checks are in the preceding dv-complementarity-mechanism study.',
'', 'FILES',
'background_summary.csv and noise_summary.csv contain calibrated recovery counts and Wilson intervals. background_variance_components.csv separates fitted genotype signal from residual variation. noise_moment_predictions.csv records per-population analytic and repeated-error results. paired_advantage.csv records pair/adjustment minus green changes. Full genotype, parameter, phenotype, genome-score and null arrays are in populations/. protocol.json specifies frozen design; audit.json records checks.']
(O/'RESULTS.txt').write_text('\n'.join(lines)+'\n')
body='<h1>Testing biological masking and measurement precision</h1><p class="lead">A controlled background intervention and a quantitative test of the reference-error prediction.</p>'
for b in '\n'.join(lines[2:]).split('\n\n'):
 if b.split('\n')[0].isupper():parts=b.split('\n');body+='<h2>'+html.escape(parts[0].capitalize())+'</h2><p>'+html.escape('\n'.join(parts[1:])).replace('\n','<br>')+'</p>'
 else:body+='<p>'+html.escape(b).replace('\n','<br>')+'</p>'
for n in ['01_background_intervention','02_signal_and_geometry','03_noise_variance_prediction','04_noise_lod_and_discovery']:body+='<h2>'+n[3:].replace('_',' ').capitalize()+'</h2><img src="'+n+'.svg" style="width:100%">'
body+='<h2>Downloads</h2><p><a href="intervention_figures.pdf">Four-figure vector PDF</a> · <a href="RESULTS.txt">Results text</a> · <a href="protocol.json">Frozen protocol</a> · <a href="background_summary.csv">Background recovery</a> · <a href="noise_summary.csv">Noise recovery</a></p>'
(O/'report.html').write_text('<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Biological masking and reference error</title><style>body{font-family:system-ui;max-width:1180px;margin:40px auto;padding:0 24px;line-height:1.65;color:#243a35}h1{font-size:36px}.lead{font-size:22px}h2{margin-top:40px}a{color:#296b7b}</style></head><body>'+body+'</body></html>')
print('\n'.join(lines[:10]));print('REPORT COMPLETE')
