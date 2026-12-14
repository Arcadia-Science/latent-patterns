"""Architecture-level summaries and editable figures for the complete bank.

Run collect.py first. Population replicates are averaged within each architecture;
the three architecture draws, not the 200 overlapping panels, define the spread
shown in each family. No post-hoc panel selection is used in the recovery curves.
"""
import os
os.environ['MPLCONFIGDIR']=str(__import__('pathlib').Path(__file__).resolve().parents[3]/'work/panel-recovery-validation/mpl')
from pathlib import Path
import json,html
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter,MaxNLocator
from matplotlib.backends.backend_pdf import PdfPages
import arcadia_pycolor as apc
O=Path(__file__).resolve().parents[1]
FAMILIES=['independent','dense_pleiotropy','sparse_dominance','mixed_interaction']
LABELS={'independent':'Independent effects','dense_pleiotropy':'Dense pleiotropy','sparse_dominance':'Sparse + dominance','mixed_interaction':'Mixed + interactions'}
COLORS=dict(zip(FAMILIES,[apc.colors.aegean.hex_code,apc.colors.amber.hex_code,apc.colors.seaweed.hex_code,apc.colors.aster.hex_code]))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#243A35','text.color':'#243A35','axes.titleweight':'bold','pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
def read(name):return pd.read_csv(O/name)
def table(frame):return frame.to_html(index=False,border=0,float_format=lambda x:f'{x:.3f}',escape=True)
def save(fig,name,pdf):
 fig.savefig(O/f'{name}.pdf',bbox_inches='tight');fig.savefig(O/f'{name}.svg',bbox_inches='tight');fig.savefig(O/f'{name}.png',dpi=175,bbox_inches='tight');pdf.savefig(fig,bbox_inches='tight');plt.close(fig)
def band(ax,d,key,percent=True):
 for f in FAMILIES:
  t=d[d.family==f];g=t.groupby('size')[key];s=g.agg(['mean','min','max']);c=COLORS[f]
  for _,a in t.groupby('architecture'):ax.plot(a['size'],a[key],color=c,alpha=.32,lw=.8)
  ax.plot(s.index,s['mean'],color=c,lw=2.3,marker='o',ms=3,label=LABELS[f])
 if percent:ax.yaxis.set_major_formatter(PercentFormatter(1))
 ax.set_xlabel('Number of measurements');ax.grid(axis='y',alpha=.18);ax.set_axisbelow(True)
def main():
 status=json.loads((O/'extraction_status.json').read_text());assert status['complete'] and status['populations']==24,status
 cfg=json.loads((O/'protocol.json').read_text());names=cfg['names']
 pd.DataFrame([dict(architecture=a['name'],family=a['family'],draw=a['draw'],**{f'genetic_log_sd_{p}':v for p,v in zip(['a','b','k','mu','Du','Dv'],a['genetic_log_sd'])}) for a in cfg['architectures']]).to_csv(O/'architecture_effect_sizes.csv',index=False)
 curves=read('population_curves.csv');loci=read('locus_metrics.csv');rem=read('population_removal.csv');con=read('replicate_concordance.csv');fixed=read('fixed_pilot_Dv_pairs.csv');hyp=read('independent_pilot_hypotheses.csv');pairs=read('pair_reproducibility.csv')
 assert len(curves)==24*18 and len(loci)==24*6 and len(con)==12*6*3
 arc=curves.groupby(['family','architecture','size'],as_index=False)[['recovery','complete_fraction','mean_loci','rank_mean']].mean()
 arc.to_csv(O/'architecture_curves.csv',index=False)
 fs=arc.groupby(['family','size']).agg(recovery=('recovery','mean'),min_architecture=('recovery','min'),max_architecture=('recovery','max'),mean_loci=('mean_loci','mean'),complete_fraction=('complete_fraction','mean'),mean_rank=('rank_mean','mean')).reset_index();fs.to_csv(O/'family_curves.csv',index=False)
 # Equal weighting of causal loci and replicate populations within architecture.
 locarc=loci.assign(any_robust_joint=loci.robust_joint_only_count>0,any_joint=loci.joint_only_count>0,any_standalone=loci.standalone_count>0).groupby(['family','architecture'],as_index=False).agg(standalone_mean=('standalone_count','mean'),joint_mean=('joint_only_count','mean'),robust_joint_mean=('robust_joint_only_count','mean'),joint_dependent_fraction=('joint_dependent','mean'),any_robust_joint_fraction=('any_robust_joint','mean'),any_standalone_fraction=('any_standalone','mean'),full_recovery=('full_recovered','mean'),full_critical_mean=('full_critical_assays','mean'))
 locarc.to_csv(O/'architecture_complementarity.csv',index=False)
 family=locarc.groupby('family').mean(numeric_only=True).reindex(FAMILIES);family.to_csv(O/'family_complementarity.csv')
 remarc=rem.groupby(['family','architecture','size'],as_index=False)[['loss_conditional','loss_unconditional','gain_unconditional']].mean();remarc.to_csv(O/'architecture_removal.csv',index=False)
 repeat=con.groupby(['family','metric']).agg(mean_jaccard=('Jaccard','mean'),nonempty_loci=('Jaccard','count'),loci_with_reproduced_pairs=('both',lambda s:int((s>0).sum())),mean_both=('both','mean'),mean_union=('either','mean')).reset_index();repeat.to_csv(O/'repeatability_summary.csv',index=False)
 # A pilot-specific pair is followed without reselecting it in another population.
 fsum=fixed.groupby(['architecture','draw','replicate','evaluation'],as_index=False).agg(primary_joint_pairs=('joint_only','sum'),robust_joint_pairs=('robust_joint','sum'),detected_pairs=('pair_detected','sum'));fsum.to_csv(O/'fixed_pair_validation_summary.csv',index=False)
 # Conditional Monte Carlo uncertainty from random assay orderings is kept
 # separate from uncertainty about biological architectures. Each ordering is
 # shared across populations; average populations before estimating its SE.
 mc=[]
 for f in FAMILIES:
  values=[]
  for a in cfg['architectures']:
   if a['family']!=f:continue
   for r in [0,1]:
    values.append(np.load(O/'populations'/f'{a["name"]}_{r}'/'decisions.npz')['curve'].mean(0))
  mean_by_order=np.mean(values,axis=0)
  for j,size in enumerate(cfg['panel_sizes']):
   mc.append(dict(family=f,size=size,conditional_MC_SE=float(np.std(mean_by_order[:,j],ddof=1)/np.sqrt(200)) if size<50 else 0.))
 mc=pd.DataFrame(mc);mc.to_csv(O/'conditional_panel_sampling_error.csv',index=False)
 with PdfPages(O/'panel_recovery_validation_figures.pdf') as pdf:
  fig,axes=plt.subplots(2,2,figsize=(11,8),sharex=True,sharey=True)
  for ax,f in zip(axes.ravel(),FAMILIES):
   t=arc[arc.family==f];g=t.groupby('size').recovery.agg(['mean','min','max']);c=COLORS[f]
   ax.fill_between(g.index,g['min'],g['max'],color=c,alpha=.12)
   for a,d in t.groupby('architecture'):ax.plot(d['size'],d.recovery,color=c,alpha=.45,lw=1,label=f'Architecture {int(a.rsplit("_",1)[1])}')
   ax.plot(g.index,g['mean'],color=c,lw=2.5,marker='o',ms=3)
   ax.set_title(LABELS[f],loc='left');ax.set_ylim(0,1.025);ax.set_xlim(1,50);ax.set_xticks([1,5,10,20,30,40,50]);ax.yaxis.set_major_formatter(PercentFormatter(1));ax.grid(axis='y',alpha=.18)
  for ax in axes[:,0]:ax.set_ylabel('Fraction of causal loci recovered')
  for ax in axes[-1]:ax.set_xlabel('Number of measurements')
  fig.suptitle('How does measurement panel size change genetic recovery?',x=.08,ha='left',fontsize=17,fontweight='bold');fig.text(.08,.923,'24 populations · 12 architectures · 250 organisms/population · limited-assay condition',fontsize=11)
  fig.text(.08,.03,'Thick line: family mean. Thin lines: 3 architecture draws, each averaged over 2 populations.\nShading: observed architecture range, not a confidence interval. 200 shared random panel orderings; genome-calibrated tests.',fontsize=9)
  fig.subplots_adjust(left=.08,right=.98,bottom=.13,top=.865,hspace=.28,wspace=.15);save(fig,'01_recovery_by_panel_size',pdf)
  fig,axes=plt.subplots(1,3,figsize=(12,4.8))
  specs=[('standalone_mean','Single measurements recovering a locus\n(mean count out of 50)'),('robust_joint_mean','Complementary pairs per locus\n(surviving the panel-family correction)'),('joint_dependent_fraction','No single-measurement detection\nbut ≥1 robust complementary pair')]
  for ax,(key,label) in zip(axes,specs):
   for i,f in enumerate(FAMILIES):
    v=locarc[locarc.family==f][key].to_numpy();ax.scatter(i+np.linspace(-.10,.10,len(v)),v,c=COLORS[f],s=40,zorder=3);ax.plot([i-.2,i+.2],[v.mean()]*2,c=COLORS[f],lw=3)
   ax.set_xticks(range(4),['Independent','Dense','Sparse +\ndominance','Mixed +\ninteractions'],rotation=25,ha='right');ax.set_title(label,fontsize=10,loc='left');ax.grid(axis='y',alpha=.18);ax.set_ylim(bottom=0)
  axes[2].yaxis.set_major_formatter(PercentFormatter(1));axes[2].set_ylim(0,min(1,max(.25,float(locarc.joint_dependent_fraction.max())*1.2)))
  fig.suptitle('Redundancy and complementarity depend on the architecture',x=.07,ha='left',fontweight='bold',fontsize=16)
  fig.text(.07,.018,'Dots: architecture draws, averaging 6 loci × 2 populations. Bars: family means.\nComplementary = pair significant, neither singleton significant. Robust pairs additionally pass a genome × 1,275-panel maximum.',fontsize=9)
  fig.subplots_adjust(left=.07,right=.98,top=.77,bottom=.26,wspace=.38);save(fig,'02_assay_redundancy_complementarity',pdf)
  fig,axes=plt.subplots(1,2,figsize=(11,5))
  band(axes[0],remarc,'loss_conditional');axes[0].set_ylabel('Loss of a detected locus after removing one assay');axes[0].set_xticks([5,10,20,50]);axes[0].set_title('Dependence on a particular assay',loc='left',fontsize=12);axes[0].set_ylim(bottom=0)
  band(axes[1],arc,'complete_fraction');axes[1].set_ylabel('Fraction of panels recovering all 6 loci');axes[1].set_title('Complete genetic recovery',loc='left',fontsize=12);axes[1].set_ylim(0,1.02);axes[1].legend(frameon=False,fontsize=9,loc='best')
  fig.suptitle('How much does each additional assay matter?',x=.08,ha='left',fontsize=15,fontweight='bold')
  fig.text(.08,.015,'Thick lines: family means; thin lines: individual architectures. Left: matched deletions from panels of 5, 10, 20 or 50.\nDeletion losses are conditional on the locus being detected in the parent panel; these are descriptive, individually calibrated comparisons.',fontsize=9)
  fig.subplots_adjust(left=.08,right=.98,top=.81,bottom=.2,wspace=.34);save(fig,'03_assay_dependence_and_complete_recovery',pdf)
  fig,ax=plt.subplots(figsize=(13,6.5));labels=[];mat=[]
  for a in ['independent_1','independent_2','independent_3']:
   for r in [0,1]:
    t=fixed[(fixed.architecture==a)&(fixed.replicate==r)];lookup={(row.assay_a_id,row.assay_b_id):row for row in t.itertuples()};row=[]
    for p in cfg['fixed_Dv_pairs']:
     v=lookup[(p['assay_a_id'],p['assay_b_id'])];row.append(3 if v.robust_joint else (2 if v.joint_only else (1 if v.pair_detected else 0)))
    mat.append(row);labels.append(f'Architecture {a[-1]}, population {r+1}'+(' (pilot)' if a=='independent_1' and r==0 else ''))
  from matplotlib.colors import ListedColormap,BoundaryNorm
  cmap=ListedColormap(['#F0F1F2','#BBCBC9',apc.colors.canary.hex_code,apc.colors.aegean.hex_code]);norm=BoundaryNorm([-.5,.5,1.5,2.5,3.5],4)
  im=ax.pcolormesh(np.array(mat),cmap=cmap,norm=norm,edgecolors='white',linewidth=.7);ax.invert_yaxis();ax.set_yticks(np.arange(6)+.5,labels)
  pairlabels=[f'{p["assay_a"]} + {p["assay_b"]}' for p in cfg['fixed_Dv_pairs']];ax.set_xticks(np.arange(18)+.5,pairlabels,rotation=50,ha='right',fontsize=8)
  fig.suptitle('Do the pilot’s 18 complementary Dv pairs reproduce?',x=.22,ha='left',fontweight='bold',fontsize=16)
  from matplotlib.patches import Patch
  fig.legend(handles=[Patch(color=cmap(i),label=l) for i,l in enumerate(['Pair not detected','Pair + ≥1 singleton detected','Joint-only, panelwise','Joint-only + panel-family correction'])],loc='upper left',bbox_to_anchor=(.215,.915),ncol=2,frameon=False,fontsize=9)
  fig.text(.02,.016,'Fixed pairs selected only from the original pilot. Joint-only status also requires both single measurements to fail.\nRows 3–6 test two new independent-effect architectures; pleiotropic loci are not relabeled as Dv. Absence of joint-only status need not mean absence of pair detection.',fontsize=9)
  fig.subplots_adjust(left=.22,right=.985,top=.79,bottom=.43);save(fig,'04_frozen_Dv_pair_validation',pdf)
  # Spatially organized matrix is only for assay pair relationships, not fields.
  pair_vmax=max(1/18,float(pairs.groupby(['family','assay_a_id','assay_b_id']).robust_joint_both.mean().max()))
  fig,axes=plt.subplots(2,2,figsize=(11,10))
  for ax,f in zip(axes.ravel(),FAMILIES):
   t=pairs[pairs.family==f];s=t.groupby(['assay_a_id','assay_b_id']).robust_joint_both.mean();mat=np.full((50,50),np.nan)
   for (a,b),v in s.items():mat[a-1,b-1]=mat[b-1,a-1]=v
   im=ax.pcolormesh(mat,cmap=apc.gradients.viridis.to_mpl_cmap(),vmin=0,vmax=pair_vmax,shading='flat');ax.invert_yaxis();ax.set_aspect('equal');ax.set_title(LABELS[f],loc='left');ax.set_xticks(np.array([1,10,20,30,40,50])-.5,[1,10,20,30,40,50]);ax.set_yticks(np.array([1,10,20,30,40,50])-.5,[1,10,20,30,40,50]);ax.set_xlabel('Measurement ID');ax.set_ylabel('Measurement ID')
  fig.subplots_adjust(left=.08,right=.88,bottom=.12,top=.89,hspace=.35,wspace=.25);cax=fig.add_axes([.91,.28,.02,.43]);cb=fig.colorbar(im,cax=cax,format=PercentFormatter(1));cb.solids.set_rasterized(False);cb.set_label('Fraction of 18 architecture–locus combinations')
  fig.suptitle('Complementary pairs reproducible in both population replicates',x=.08,ha='left',fontsize=15,fontweight='bold');fig.text(.08,.025,'Color = fraction of 6 loci × 3 architectures showing the same robust joint-only pair in both populations.\nEach pair passes the genome × 1,275-panel correction in both; singletons fail their individual genome-wide tests.\nMeasurement IDs match measurement_registry.csv. Zero means no replicated joint-only detection, not no information.',fontsize=9);save(fig,'05_reproducible_pair_map',pdf)
 registry=pd.DataFrame({'measurement_id':np.arange(1,51),'name':names});registry.to_csv(O/'measurement_registry.csv',index=False)
 # Recoverability within each architecture is also a useful denominator for the
 # complementarity percentages: hard-to-detect loci can have no successful pair.
 key=fs[fs['size'].isin([1,5,10,20,50])].copy();key['family']=key.family.map(LABELS)
 display=key[['family','size','mean_loci','recovery','min_architecture','max_architecture','complete_fraction']]
 famdisplay=family.reset_index();famdisplay['family']=famdisplay.family.map(LABELS)
 newfixed=fsum[fsum.evaluation=='new_architecture'];same=fsum[fsum.evaluation=='same_architecture_repeat'].iloc[0]
 n_robust=int(loci.joint_dependent.sum());nl=len(loci)
 repeat_joint=repeat[repeat.metric=='robust_joint'];replicated=int(repeat_joint.loci_with_reproduced_pairs.sum())
 total_arch_loci=12*6
 final=fs[fs['size']==50].set_index('family')
 lines=['Panel recovery and assay complementarity across 24 populations','',
 'Design: 12 genetic architectures, 2 populations each, n=250; limited-assay condition. The original pilot is included once; 23 population analyses are new. Four families each have only 3 architecture draws.',
 'All 50 frozen measurements were eligible, including legacy controls and redundancies. Sizes 1–10, then 15–50 by 5; 200 shared random orderings. Each panel uses a joint-trait marginal additive-plus-dominance marker test, calibrated against 999 genome-wide genotype permutations.',
 '', 'Full-panel recovery (family mean; observed architecture range):']
 for f in FAMILIES:
  v=final.loc[f];lines.append(f'{LABELS[f]}: {100*v.recovery:.1f}% ({100*v.min_architecture:.1f}–{100*v.max_architecture:.1f}%), {v.mean_loci:.2f}/6 loci.')
 lines+=['',f'{n_robust}/{nl} population–locus cases have no significant singleton but at least one joint-only pair that also passes the whole singleton/pair-family correction.',f'{replicated}/{total_arch_loci} architecture–locus combinations have at least one such robust joint-only pair in both population replicates.',
 '',f'Of the 18 fixed pilot Dv pairs, {int(same.robust_joint_pairs)} retain robust joint-only status in the other population of the same architecture. The four populations from two new independent-effect architectures retain {", ".join(str(int(v)) for v in newfixed.robust_joint_pairs)} /18 respectively. These counts concern frozen pairs, not the number of newly found pairs.',
 '', 'Interpretation: panel size, assay redundancy and complementarity are properties of the measurement–architecture–inference combination. A pair can improve calibrated detection even when neither marginal assay does. This is not evidence of genetic epistasis or a formal information-theoretic synergy claim.',
 'Scope: family comparisons combine differences in effects and sampled effect sizes. For example, the Dv genetic log-SD is 0.050 in independent architecture 1 versus 0.118 in architecture 2, so shifts in standalone detectability can reflect signal strength as well as how measurements combine. Three draws per family cannot establish a universal ranking. Mixed-interaction simulations are still tested using marginal marker effects, so unrecovered loci can reflect the inference target as well as assay limitations. The original 37 measurements are unchanged by the limited scenario; that manipulation applies to the 13 extensions.',
 'Uncertainty: each curve first averages over 200 overlapping panels, then 2 population replicates within architecture. Shading is the range across 3 architectures; it is not a confidence interval. At 50 measurements there is one unique panel; repeating its order does not supply independent evidence.',
 'Calibration: primary tests are individually genome-calibrated. Robust joint-only pairs also pass a maximum over all 1,275 singleton/pair panels and the genome; singleton failures retain their primary definition. These sensitivity tests do not establish strong family-wise control under every configuration of causal alternatives. Deletion losses are descriptive threshold changes, not a formal conditional-independence test.',
 'Assay meanings: counts refer to the 50 frozen measurement definitions, including controls and redundant outputs, rather than 50 distinct laboratory assays. expression_u and expression_v are model production-driver proxies, not simulated RNA assays. A locus being lost after deletion from the full panel does not prove that every smaller subset without that assay must fail.',
 '', 'See family_curves.csv, family_complementarity.csv, repeatability_summary.csv, independent_pilot_hypotheses.csv and fixed_pair_validation_summary.csv for exact values.']
 for size in [20,10,5]:
  values=fs[fs['size']==size].set_index('family')
  lines.insert(10,f'With {size} randomly selected measurements, family-mean recovery is '+', '.join(f'{LABELS[f]} {100*values.loc[f,"recovery"]:.1f}%' for f in FAMILIES)+'.')
 a_result=f'Across the 6 independent-effect populations, U expression alone detects a in {int(hyp.a_standalone_U.sum())}/6; some other singleton detects it in {int((hyp.a_other_standalones>0).sum())}/6. The full panel detects a in {int(hyp.a_full.sum())}/6 and the full panel without U expression does so in {int(hyp.a_full_without_U.sum())}/6.'
 lines.insert(next(i for i,v in enumerate(lines) if v.startswith('Interpretation:')),a_result)
 example=fixed[(fixed.assay_a=='mean_u')&(fixed.assay_b=='mean_green')]
 lines.insert(next(i for i,v in enumerate(lines) if v.startswith('Interpretation:')),f'For the illustrative frozen pair mean U + mean green reflectance, Dv is joint-only in {int(example.joint_only.sum())}/6 independent-effect population cases and survives the full singleton/pair-family correction in {int(example.robust_joint.sum())}/6. These are 3 architectures with 2 populations each, including the original pilot.')
 lines.append(f'Conditional Monte Carlo precision: the largest family-mean recovery SE attributable to the 200 random orderings is {100*mc.conditional_MC_SE.max():.2f} percentage points. This conditions on the saved populations and does not measure uncertainty across possible architectures.')
 (O/'RESULTS.txt').write_text('\n'.join(lines)+'\n')
 body=''.join(f'<p>{html.escape(p)}</p>' for p in [' '.join(lines[2:4])])
 figures=[('01_recovery_by_panel_size','Recovery versus panel size'),('02_assay_redundancy_complementarity','Assay redundancy and complementarity'),('03_assay_dependence_and_complete_recovery','Deletion sensitivity and complete recovery'),('04_frozen_Dv_pair_validation','Fixed pilot-pair validation'),('05_reproducible_pair_map','Reproducible pair relationships')]
 interpret_index=next(i for i,v in enumerate(lines) if v.startswith('Interpretation:'))
 body+='<h2>Main results</h2>'+''.join(f'<p>{html.escape(p)}</p>' for p in lines[5:interpret_index] if p)
 for stem,title in figures:body+=f'<h2>{title}</h2><img src="{stem}.svg" alt="{title}"><p><a href="{stem}.pdf">Vector PDF</a> · <a href="{stem}.svg">Editable SVG</a></p>'
 body+='<h2>Recovery at selected panel sizes</h2>'+table(display)
 body+='<h2>Complementarity, averaged at architecture level</h2>'+table(famdisplay)
 body+='<h2>Pilot-specific hypotheses in independent-effect architectures</h2>'+table(hyp)+'<p>Population labels 0 and 1 correspond to populations 1 and 2 in the figures.</p>'+table(fsum)
 body+='<h2>Reproducibility across population replicates</h2>'+table(repeat)+'<p>Jaccard is intersection/union for the same architecture and locus; undefined empty unions are excluded from its mean. Counts out of 18 architecture–locus combinations per family.</p>'
 body+='<h2>Interpretation and limits</h2>'+''.join(f'<p>{html.escape(p)}</p>' for p in lines[interpret_index:] if p)
 body+='<h2>Data and reproducibility</h2><p><a href="panel_recovery_validation_figures.pdf">All five figures (PDF)</a> · <a href="RESULTS.txt">Results text</a> · <a href="protocol.json">Locked analysis protocol</a> · <a href="measurement_registry.csv">Measurement IDs</a> · <a href="README.txt">File guide and rerun instructions</a></p>'
 (O/'report.html').write_text('<!doctype html><html><head><meta charset="utf-8"><title>Panel recovery across genetic architectures</title><style>body{max-width:1180px;margin:45px auto;padding:0 25px;font:16px/1.55 system-ui;color:#243a35}h1,h2{line-height:1.2}h1{font-size:34px}h2{margin-top:48px}img{width:100%;height:auto}table{font-size:11px;border-collapse:collapse;display:block;overflow:auto}th,td{padding:7px;border-bottom:1px solid #ddd;text-align:left}th{background:#eef3f3}a{color:#237e91}</style></head><body><h1>Measurement panels across genetic architectures</h1><p>24 populations · 12 architectures · 50 frozen measurement definitions</p>'+body+'</body></html>')
 print('\n'.join(lines))
if __name__=='__main__':main()
