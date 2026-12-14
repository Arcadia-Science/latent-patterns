"""Figures and conditional random-panel summaries; reusable across saved runs."""
import os
os.environ.setdefault('MPLCONFIGDIR',str(__import__('pathlib').Path.cwd()/'work/panel-size-recovery-pilot/mpl'))
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import arcadia_pycolor as apc
from html import escape

def main():
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=Path(__file__).resolve().parents[1]);args=p.parse_args();out=args.output.resolve()
 cfg=json.loads((out/'protocol.json').read_text());checks=json.loads((out/'checks.json').read_text())
 for path,h in cfg['source_hashes'].items():assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==h,(path,'changed')
 assert hashlib.sha256(Path(cfg['population']).read_bytes()).hexdigest()==cfg['population_sha256']
 z=np.load(out/'mapping.npz');orders=np.load(out/'orderings.npy');sizes=np.array(cfg['panel_sizes']);lod=z['lod'];null=z['null_maxima'];ranks=z['ranks'];markers=cfg['architecture']['markers'];causal=lod[markers]
 pvals=(1+(null[:,None]>=causal[None]).sum(axis=0))/(len(null)+1);hit=pvals<=cfg['alpha'];counts=hit.sum(0);frac=counts/len(markers)
 assert counts.shape==(cfg['orderings'],len(sizes))
 if 50 in sizes:assert np.ptp(counts[:,list(sizes).index(50)])==0
 B=np.array(cfg['architecture']['B']);D=np.array(cfg['architecture']['D']);C=np.array(cfg['architecture']['C']);params=['a','b','k','mu','Du','Dv']
 labels=[]
 for l,m in enumerate(markers):
  affected=np.where(abs(B[l])+abs(D[l])>1e-12)[0]
  if len(affected)==1 and not np.any(C):label=params[affected[0]]
  else:label=f'Locus {l+1}'
  labels.append(label)
 # Bootstrap whole random orderings, retaining dependence across panel sizes.
 # This represents panel-sampling Monte Carlo uncertainty, not biological power.
 rng=np.random.default_rng(2028150002);ix=rng.integers(0,len(orders),(4000,len(orders)));boot=frac[ix].mean(1)
 rows=[];panelrows=[];locusrows=[]
 for j,k in enumerate(sizes):
  threshold=np.quantile(null[:,:,j],.95,axis=0,method='higher')
  rows.append(dict(panel_size=int(k),mean_recovery=frac[:,j].mean(),mean_qtl_count=counts[:,j].mean(),median_qtl_count=float(np.median(counts[:,j])),panel_p05=np.quantile(frac[:,j],.05),panel_p95=np.quantile(frac[:,j],.95),mc_mean_low=np.quantile(boot[:,j],.025),mc_mean_high=np.quantile(boot[:,j],.975),probability_all_loci=np.mean(counts[:,j]==len(markers)),probability_at_least_5=np.mean(counts[:,j]>=5),rank_mean=ranks[:,j].mean(),rank_min=int(ranks[:,j].min()),rank_max=int(ranks[:,j].max()),median_null_LOD_threshold=float(np.median(threshold)),unique_sampled_panels=len({tuple(sorted(x[:k])) for x in orders})))
  for c in range(len(orders)):
   panelrows.append(dict(ordering=c+1,panel_size=int(k),rank=int(ranks[c,j]),recovered=int(counts[c,j]),fraction_recovered=frac[c,j],threshold=threshold[c],measurements=';'.join(cfg['names'][i] for i in orders[c,:k])))
  for l,m in enumerate(markers):
   locusrows.append(dict(panel_size=int(k),locus=l+1,label=labels[l],marker_zero_based=m,chromosome=m//100+1,position_cM=m%100,recovery=hit[l,:,j].mean(),median_LOD=float(np.median(causal[l,:,j]))))
 summary=pd.DataFrame(rows);summary.to_csv(out/'recovery_curve.csv',index=False)
 pd.DataFrame(panelrows).to_csv(out/'panel_results.csv',index=False)
 locus=pd.DataFrame(locusrows);locus.to_csv(out/'locus_recovery.csv',index=False)
 raw=[]
 for l,m in enumerate(markers):
  for c in range(len(orders)):
   for j,k in enumerate(sizes):raw.append(dict(locus=l+1,label=labels[l],marker_zero_based=m,ordering=c+1,panel_size=int(k),LOD=causal[l,c,j],pvalue=pvals[l,c,j],detected=bool(hit[l,c,j])))
 pd.DataFrame(raw).to_csv(out/'locus_tests.csv',index=False)
 inclusion=[];agreements=[]
 for m,name in enumerate(cfg['names']):
  present=np.stack([(orders[:,:k]==m).any(1) for k in sizes],axis=1)
  for l,label in enumerate(labels):
   agreements.append(dict(measurement=name,locus=label,detection_inclusion_agreement=float(np.mean(present==hit[l]))))
   for j,k in enumerate(sizes):
    yes=present[:,j];no=~yes
    inclusion.append(dict(measurement=name,locus=label,panel_size=int(k),n_included=int(yes.sum()),n_excluded=int(no.sum()),recovery_when_included=float(hit[l,yes,j].mean()) if yes.any() else np.nan,recovery_when_excluded=float(hit[l,no,j].mean()) if no.any() else np.nan))
 pd.DataFrame(inclusion).to_csv(out/'assay_inclusion_diagnostics.csv',index=False)
 pd.DataFrame(agreements).to_csv(out/'assay_detection_agreement.csv',index=False)
 interpretation=''
 if 'a' in labels and 'expression_u' in cfg['names'] and 1 in sizes:
  l=labels.index('a');m=cfg['names'].index('expression_u');inc=np.stack([(orders[:,:k]==m).any(1) for k in sizes],axis=1)
  if np.array_equal(inc,hit[l]):
   interpretation='<p><strong>The rising tail mostly reflects finding a particular assay.</strong> Across every evaluated panel, detecting the production-rate locus a coincided exactly with including U expression. The assay itself detects a alone in this population. This does not mean fifty simultaneous assays are required. It means larger random panels are more likely to contain a useful measurement. This is a descriptive observation on this sample, not proof that no other combination could recover a. The expression assay is a direct production-driver proxy in the model, which limits biological extrapolation.</p>'

 gains=[]
 for j in range(1,len(sizes)):
  delta=frac[:,j]-frac[:,j-1];bs=delta[ix].mean(1)
  gains.append(dict(from_size=int(sizes[j-1]),to_size=int(sizes[j]),added=int(sizes[j]-sizes[j-1]),mean_recovery_gain=delta.mean(),gain_per_added_measurement=delta.mean()/(sizes[j]-sizes[j-1]),mc_low=np.quantile(bs,.025),mc_high=np.quantile(bs,.975),fraction_panels_improving=np.mean(delta>0),fraction_panels_declining=np.mean(delta<0),fraction_panels_unchanged=np.mean(delta==0)))
 gain=pd.DataFrame(gains);gain.to_csv(out/'paired_gains.csv',index=False)
 # Indicate the coarse Monte Carlo calibration resolution near the cutoff.
 boundary=np.sum((pvals>=.04)&(pvals<=.06),axis=(0,1))
 pd.DataFrame({'panel_size':sizes,'locus_panel_tests_p_04_to_06':boundary,'total_locus_panel_tests':len(markers)*len(orders)}).to_csv(out/'calibration_boundary.csv',index=False)
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
 (out/'figures').mkdir(exist_ok=True)
 def save(fig,name):
  for ext in ['pdf','svg','png']:fig.savefig(out/'figures'/f'{name}.{ext}',dpi=180,bbox_inches='tight')
  plt.close(fig)
 title=f"{cfg['architecture']['name']} | n = {cfg['n']} | {cfg['scenario']} assays | {cfg['orderings']} random orderings"
 fig,ax=plt.subplots(figsize=(10.2,6.4))
 ax.fill_between(sizes,100*summary.panel_p05,100*summary.panel_p95,color=apc.aegean,alpha=.17,label='Middle 90% of sampled panels')
 ax.fill_between(sizes,100*summary.mc_mean_low,100*summary.mc_mean_high,color=apc.seaweed,alpha=.42,label='95% Monte Carlo interval for mean')
 ax.plot(sizes,100*summary.mean_recovery,color=apc.seaweed,marker='o',lw=2.5,markersize=4,label='Mean causal-locus recovery')
 ax.set(xlabel='Number of measurements in panel',ylabel='Causal loci recovered (%)',xlim=(0,51),ylim=(-2,103),xticks=[1,5,10,15,20,25,30,35,40,45,50])
 ax.set_title('How much does measuring more improve genetic discovery?',loc='left',fontsize=17,pad=36)
 ax.text(0,1.035,title,transform=ax.transAxes,color=apc.forest,fontsize=10)
 ax.yaxis.set_major_locator(MultipleLocator(20));ax.grid(axis='y',alpha=.15)
 ax.legend(loc='lower right',frameon=False,fontsize=10)
 fig.text(.095,.012,'All 50 definitions are eligible, including controls and redundancies; no fixed baseline.\nPanels are nested within orderings. Calibration: genome-wide maximum, 999 permutations per panel.\nIntervals are conditional on this population and permutation bank—not uncertainty across biological populations.',fontsize=9,color=apc.forest)
 fig.tight_layout(rect=[0,.15,1,1]);save(fig,'panel_size_recovery')
 fig,axes=plt.subplots(1,2,figsize=(13,5.2))
 colors=[apc.aegean,apc.amber,apc.seaweed,apc.aster,apc.dragon,apc.canary]
 for l,label in enumerate(labels):axes[0].plot(sizes,100*hit[l].mean(0),marker='o',lw=1.8,markersize=3,color=colors[l%6],label=label)
 axes[0].set(xlabel='Number of measurements',ylabel='Panels detecting the causal locus (%)',ylim=(-2,103),xlim=(0,51),title='A  Which loci are recovered as panels grow?')
 axes[0].legend(frameon=False,ncol=3,loc='lower right');axes[0].grid(axis='y',alpha=.15)
 axes[1].plot(sizes,100*summary.probability_all_loci,color=apc.seaweed,marker='o',lw=2,label='All six loci')
 axes[1].plot(sizes,100*summary.probability_at_least_5,color=apc.aegean,marker='o',lw=2,label='At least five loci')
 axes[1].set(xlabel='Number of measurements',ylabel='Sampled panels meeting target (%)',ylim=(-2,103),xlim=(0,51),title='B  How often is recovery nearly complete?');axes[1].legend(frameon=False);axes[1].grid(axis='y',alpha=.15)
 fig.suptitle(title,fontsize=11,color=apc.forest,y=1.02);fig.tight_layout();save(fig,'locus_and_complete_recovery')
 fig,axes=plt.subplots(1,2,figsize=(12,4.8))
 axes[0].plot(sizes,sizes,color=apc.chateau,ls='--',label='One dimension per measurement')
 axes[0].fill_between(sizes,summary.rank_min,summary.rank_max,color=apc.aegean,alpha=.2)
 axes[0].plot(sizes,summary.rank_mean,color=apc.aegean,marker='o',label='Mean effective rank')
 axes[0].set(xlabel='Number of measurements',ylabel='Independent phenotype dimensions',title='A  Measurements versus independent dimensions');axes[0].legend(frameon=False,fontsize=9)
 axes[1].axhline(0,color=apc.chateau,lw=1)
 axes[1].plot(gain.to_size,100*gain.gain_per_added_measurement,color=apc.seaweed,marker='o')
 axes[1].set(xlabel='Panel size after adding measurements',ylabel='Mean gain per added measurement\n(percentage points)',title='B  Diminishing returns')
 fig.text(.1,.01,'For sizes above 10, gains are averaged over each five-measurement step. Rank-zero panels are retained with no discoveries.',fontsize=9,color=apc.forest)
 fig.tight_layout(rect=[0,.10,1,1]);save(fig,'rank_and_marginal_gain')
 # Readable reusable report; no claim that this one-population curve is power
 # averaged across repeat experiments or independent biological architectures.
 display=summary[summary.panel_size.isin([1,2,5,6,10,15,20,30,40,50])][['panel_size','mean_recovery','probability_all_loci','rank_mean']].copy()
 for col in ['mean_recovery','probability_all_loci']:display[col]=(100*display[col]).round(1)
 display['rank_mean']=display.rank_mean.round(1)
 note=f"The full panel has effective rank {checks['full_rank']} rather than 50. Constant and linearly dependent measurements are retained in the sampling pool but add no independent direction to the joint test."
 select_table=locus[locus.panel_size.isin([1,5,10,20,50])].pivot(index='label',columns='panel_size',values='recovery').mul(100).round(1)
 html=f'''<!doctype html><html><head><meta charset="utf-8"><title>Random panel size and QTL recovery</title><style>body{{max-width:1100px;margin:40px auto;padding:0 25px;font:17px/1.55 system-ui;color:#243c36}}h1,h2{{line-height:1.2}}img{{width:100%}}table{{border-collapse:collapse;font-size:14px}}td,th{{border:1px solid #ddd;padding:9px}}a{{color:#246696}}.note{{background:#eef4f1;padding:18px}}</style></head><body>
<h1>Random panel size and genetic discovery</h1>
<p>{escape(title)}. One fixed population; all 50 frozen measurement definitions; no mandatory baseline.</p>
<img src="figures/panel_size_recovery.svg" alt="Panel size versus calibrated recovery">
<p class="note">This curve estimates recovery across randomly selected measurement panels, conditional on one fixed population. It is not mapping power averaged across independent populations. Panel-to-panel spread and Monte Carlo uncertainty of the mean are shown separately.</p>
<h2>Initial results</h2>{display.to_html(index=False,border=0)}
<p>Columns after panel size show average causal-locus recovery (%), panels recovering every causal locus (%), and mean effective rank. At size 50 every ordering is the same panel, so its spread and panel-sampling uncertainty are exactly zero. That does not imply zero biological uncertainty.</p>
<img src="figures/locus_and_complete_recovery.svg" alt="Locus-specific recovery and complete recovery">
<h2>Which genetic effects are being recovered?</h2>{select_table.to_html(border=0)}
<p>Entries are the percentage of sampled panels detecting each causal locus. Here each locus affects one parameter, so labels identify that parameter. Marker locations and genetic coefficients are recorded in protocol.json. This is the first independent-effects architecture in the earlier validation bank, chosen by file order for method development, not by searching for a particular curve shape.</p>
{interpretation}
<h2>How the experiment works</h2>
<p>Each of {cfg['orderings']} independent random permutations of the 50 measurement names defines a nested sequence of panels. We evaluate sizes {', '.join(map(str,sizes))}. A prefix of a uniform random ordering is a uniformly random subset at that size. The same organisms and genotype permutation bank are used throughout, supporting paired comparisons.</p>
<p>Each panel is tested with a marginal additive-plus-dominance joint-trait Wilks LOD scan. We calibrate against the maximum LOD across {cfg['markers']} markers using {cfg['permutations']} shared row permutations. At each causal marker, p = (1 + number of null maxima at least as large as observed LOD)/(B + 1). Significance is p ≤ 0.05. Calibration is panel-specific; this is not family-wise control across all panels, sizes or post-hoc selections. It detects significance at causal markers, not necessarily their precise localization.</p>
<p>All 50 definitions remain in the pool, including explicit shuffled controls, linear-redundancy traits and the constant one-pixel contrast. This matches the requested endpoint but answers a full-panel-pool question, not the optimal acquisition of 50 distinct assays. Counts also do not represent equal laboratory cost.</p>
<img src="figures/rank_and_marginal_gain.svg" alt="Effective rank and marginal gains">
<p>{note}</p>
<h2>Computation and checks</h2>
<p>The simulator was not rerun. Nested orthonormal bases share matrix calculations across all panels without replacing the permutation calibration. Every panel rank agrees with a separate singular-value decomposition. Direct regression checks gave maximum observed-LOD discrepancy {checks['direct_regression_max_error']:.2g}; full-panel LOD invariance across orderings was {checks.get('full_panel_order_invariance_LOD_error',0):.2g}. Detailed tests are in checks.json.</p>
<h2>What the curve can and cannot establish</h2>
<p>A flattening curve can reflect already-recovered loci, redundancy or inference limits. Individual nested panels may lose discoveries even when the average increases; paired_gains.csv records both gains and losses. The 999-permutation bank has finite precision near the significance cutoff; the bootstrap interval does not include this calibration uncertainty. Nor does it include genetic-population variation or architectural uncertainty.</p>
<p>The shaded panel range is the empirical 5th–95th percentile. The narrower interval resamples entire measurement orderings 4,000 times, preserving dependence across sizes. Interpolated lines connect evaluated sizes; there are no evaluations at intervening sizes above ten. The full panel and repeated small subsets are not independent experiments.</p>
<p>The next application can use the same saved measurement orderings and genotype-permutation seed on a different population, making contrasts in curve shape easier to interpret. Independent population replication is still needed before describing the curves as general discovery probabilities.</p>
<h2>Files and reuse</h2>
<p><a href="README.txt">Run instructions</a> · <a href="figures/panel_size_recovery.pdf">Main vector PDF</a> · <a href="figures/panel_size_recovery.svg">Editable SVG</a> · <a href="recovery_curve.csv">Curve values</a> · <a href="paired_gains.csv">Paired gains/losses</a> · <a href="locus_recovery.csv">Locus curves</a> · <a href="code/panel_curve.py">Reusable mapping driver</a></p>
</body></html>'''
 (out/'report.html').write_text(html)
 (out/'RESULTS.txt').write_text(title+'\n\n'+display.to_string(index=False)+'\n\nRecovery by causal parameter (%):\n'+select_table.to_string()+'\n\n'+note+'\nConditional on one population; not across-population mapping power.\n')
 print(display.to_string(index=False));print(select_table.to_string());print('Individual-step decreases',int(np.sum(np.diff(counts,axis=1)<0)))
if __name__=='__main__':main()
