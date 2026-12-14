"""Descriptive assay sufficiency, joint-only detection and matched deletion."""
import os
os.environ.setdefault('MPLCONFIGDIR',str(__import__('pathlib').Path.cwd()/'work/assay-complementarity-pilot/mpl'))
from pathlib import Path
import argparse,json,hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Patch
import arcadia_pycolor as apc
from html import escape

def read(p):return json.loads(Path(p).read_text())
def dump(p,x):Path(p).write_text(json.dumps(x,indent=2)+'\n')
def main():
 parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,default=Path(__file__).resolve().parents[1]);args=parser.parse_args();O=args.output.resolve();q=read(O/'protocol.json');p=read(O/'panels.json');names=q['names'];markers=q['architecture']['markers'];B=np.array(q['architecture']['B']);D=np.array(q['architecture']['D']);C=np.array(q['architecture']['C'])
 for f,h in q['source_hashes'].items():assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==h
 labels=[];pn=['a','b','k','mu','Du','Dv']
 for l in range(len(markers)):
  affected=np.where(abs(B[l])+abs(D[l])>1e-12)[0]
  labels.append(pn[affected[0]] if len(affected)==1 and not np.any(C) else f'Locus {l+1}')
 show=sorted(range(len(labels)),key=lambda l:pn.index(labels[l]) if labels[l] in pn else l)
 z=np.load(O/'singletons_pairs.npz');lod=z['lod'][markers];null=z['null_maxima'];pv=np.stack([(1+(null>=v).sum(0))/(len(null)+1) for v in lod]);hit=pv<=q['alpha']
 globalmax=null.max(1);family_p=np.stack([(1+(globalmax[:,None]>=v).sum(0))/(len(null)+1) for v in lod]);fh=family_p<=q['alpha']
 singles=hit[:,:50];fs=fh[:,:50];pair=p['small'][50:];L=len(markers)
 singletonrows=[];pairrows=[];catalog=[]
 for i,name in enumerate(names):
  catalog.append(dict(assay_id=i+1,measurement=name,loci_detected_alone=int(singles[:,i].sum()),detected_labels=';'.join(labels[l] for l in range(L) if singles[l,i])))
  for l in range(L):singletonrows.append(dict(locus=labels[l],marker_zero_based=markers[l],assay_id=i+1,measurement=name,LOD=lod[l,i],genomewide_p=pv[l,i],detected=bool(singles[l,i]),genome_and_assay_family_p=family_p[l,i],family_detected=bool(fs[l,i])))
 joint=np.zeros((L,len(pair)),bool);fj=np.zeros_like(joint)
 for t,(a,b) in enumerate(pair):
  j=50+t
  for l in range(L):
   joint[l,t]=hit[l,j] and not singles[l,a] and not singles[l,b]
   fj[l,t]=fh[l,j] and not fs[l,a] and not fs[l,b]
   cls='joint_only' if joint[l,t] else ('detected_with_standalone_support' if hit[l,j] else ('lost_despite_singleton_detection' if singles[l,a] or singles[l,b] else 'not_detected'))
   pairrows.append(dict(locus=labels[l],assay_a_id=a+1,assay_b_id=b+1,assay_a=names[a],assay_b=names[b],pair_LOD=lod[l,j],pair_p=pv[l,j],a_LOD=lod[l,a],b_LOD=lod[l,b],a_p=pv[l,a],b_p=pv[l,b],pair_detected=bool(hit[l,j]),a_detected=bool(singles[l,a]),b_detected=bool(singles[l,b]),classification=cls,joint_only=bool(joint[l,t]),family_pair_p=family_p[l,j],family_joint_only=bool(fj[l,t]),primary_joint_only_survives_family=bool(joint[l,t] and fh[l,j]),LOD_minus_best_single=lod[l,j]-max(lod[l,a],lod[l,b])))
 single=pd.DataFrame(singletonrows);pairs=pd.DataFrame(pairrows)
 single.to_csv(O/'singleton_tests.csv',index=False);pairs.to_csv(O/'pair_tests.csv',index=False);pd.DataFrame(catalog).to_csv(O/'assay_catalog.csv',index=False)
 # Deletion p-values are computed afresh for each reduced phenotype panel.
 z=np.load(O/'removals.npz');rlod=z['lod'][markers];rn=z['null_maxima'];rp=np.stack([(1+(rn>=v).sum(0))/(len(rn)+1) for v in rlod]);rh=rp<=q['alpha'];np_=len(p['parents']);rows=[]
 for c,(parent,removed) in enumerate(p['children']):
  reduced=np_+c;meta=p['parent_metadata'][parent]
  for l,label in enumerate(labels):
   before=bool(rh[l,parent]);after=bool(rh[l,reduced])
   rows.append(dict(locus=label,assay_id=removed+1,measurement=names[removed],parent_id=parent,ordering=meta['ordering'],panel_size=meta['size'],parent_detected=before,reduced_detected=after,loss=before and not after,gain=not before and after,parent_LOD=rlod[l,parent],reduced_LOD=rlod[l,reduced],parent_p=rp[l,parent],reduced_p=rp[l,reduced],parent_rank=int(z['ranks'][parent]),reduced_rank=int(z['ranks'][reduced]),parent_members=';'.join(names[j] for j in p['parents'][parent])))
 deletions=pd.DataFrame(rows);deletions.to_csv(O/'deletion_tests.csv',index=False)
 removal=deletions.groupby(['locus','assay_id','measurement','panel_size']).agg(contexts=('loss','size'),detected_parents=('parent_detected','sum'),losses=('loss','sum'),gains=('gain','sum'),mean_LOD_change_on_removal=('parent_LOD','mean')).reset_index()
 # Continuous differences are useful alongside threshold crossings, but a raw
 # LOD difference is not a test of incremental information or interaction.
 dif=deletions.assign(delta=deletions.reduced_LOD-deletions.parent_LOD).groupby(['locus','assay_id','measurement','panel_size']).delta.mean().reset_index(name='mean_reduced_minus_parent_LOD')
 removal=removal.drop(columns='mean_LOD_change_on_removal').merge(dif)
 removal['loss_fraction_all_contexts']=removal.losses/removal.contexts
 removal['loss_fraction_detected_parents']=removal.losses/removal.detected_parents.replace(0,np.nan)
 removal['gain_fraction_all_contexts']=removal.gains/removal.contexts
 removal.to_csv(O/'removal_summary.csv',index=False)
 full=deletions[deletions.panel_size==50];full.to_csv(O/'full_panel_deletions.csv',index=False)
 summary=[]
 for l in show:
  n=int(singles[l].sum());eligible=(50-n)*(49-n)//2;keep=pairs[pairs.locus==labels[l]]
  summary.append(dict(locus=labels[l],standalone_assays=n,non_standalone_assays=50-n,joint_only_pairs=int(joint[l].sum()),eligible_neither_single_pairs=eligible,joint_only_fraction_eligible=float(joint[l].sum()/eligible) if eligible else np.nan,primary_joint_only_survives_family=int(keep.primary_joint_only_survives_family.sum()),family_singletons=int(fs[l].sum()),family_joint_only_pairs=int(fj[l].sum()),pairs_with_singleton_support_but_lost=int((keep.classification=='lost_despite_singleton_detection').sum()),full_panel_detected=bool(rh[l,np_-1]),assay_deletions_losing_full_panel=int(full[full.locus==labels[l]].loss.sum()),critical_full_panel_assays=';'.join(full[(full.locus==labels[l])&full.loss].measurement)))
 summary=pd.DataFrame(summary);summary.to_csv(O/'locus_summary.csv',index=False)
 # Top examples are explicitly post-hoc illustrations, not a validated shortlist.
 examples=pairs[pairs.joint_only].sort_values(['locus','pair_LOD'],ascending=[True,False]).groupby('locus').head(5)
 examples.to_csv(O/'illustrative_pairs.csv',index=False)
 # Per-assay participation in complementary pairs: how many different partners
 # reveal a locus when neither constituent was significant alone?
 participants=[]
 for i,name in enumerate(names):
  for l,label in enumerate(labels):
   ix=[t for t,ab in enumerate(pair) if i in ab]
   participants.append(dict(locus=label,assay_id=i+1,measurement=name,joint_only_partners=int(joint[l,ix].sum()),singleton_detected=bool(singles[l,i])))
 pd.DataFrame(participants).to_csv(O/'joint_only_partners.csv',index=False)
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
 (O/'figures').mkdir(exist_ok=True)
 def save(fig,name):
  for ext in ['pdf','svg','png']:fig.savefig(O/'figures'/f'{name}.{ext}',bbox_inches='tight',dpi=180)
  plt.close(fig)
 fig,axes=plt.subplots(1,3,figsize=(13.5,4.8));x=np.arange(L);labs=summary.locus.tolist()
 axes[0].bar(x,summary.standalone_assays,color=apc.aegean);axes[0].set(ylabel='Successful assays (out of 50)',ylim=(0,50),title='A  Standalone detection')
 axes[1].bar(x,summary.joint_only_pairs,color=apc.amber,label='Panel-specific calibration');axes[1].bar(x,summary.primary_joint_only_survives_family,color=apc.dragon,width=.35,label='Also survives assay-family correction');axes[1].set(ylabel='Joint-only pairs (out of 1,225)',title='B  Neither alone, but together')
 axes[1].set_ylim(0,max(1,float(summary.joint_only_pairs.max()))*1.42);axes[1].legend(frameon=False,fontsize=8,loc='upper left')
 axes[2].bar(x,summary.assay_deletions_losing_full_panel,color=apc.seaweed);axes[2].set(ylabel='Deletions that lose detection\n(out of 50)',title='C  Removing one assay from all 50',ylim=(0,max(2,int(summary.assay_deletions_losing_full_panel.max())+1)));axes[2].yaxis.set_major_locator(__import__('matplotlib').ticker.MaxNLocator(integer=True))
 for ax,values in zip(axes,[summary.standalone_assays,summary.joint_only_pairs,summary.assay_deletions_losing_full_panel]):
  ax.set_xticks(x,labs);ax.set_xlabel('Causal parameter');ax.grid(axis='y',alpha=.12);ax.set_axisbelow(True)
  for j,v in enumerate(values):ax.text(j,v+.02*ax.get_ylim()[1],str(v),ha='center',fontsize=10)
 fig.suptitle('Different genetic effects require different measurement strategies',fontsize=16,y=1.02)
 fig.text(.08,.015,f"One fixed population: {q['architecture']['name']}, n = {q['n']}, {q['scenario']} assays. Joint-only detection is not a test of synergy.\nAll tests use 999 genome-wide permutations; panel B adds a sensitivity correction across all 1,275 singleton/pair tests.",fontsize=9,color=apc.forest)
 fig.tight_layout(rect=[0,.14,1,1]);save(fig,'assay_complementarity_summary')
 # All 50 singletons: LOD heatmap with separate significance markers.
 fig,ax=plt.subplots(figsize=(8.6,14.5));vals=lod[show,:50].T
 image=ax.pcolormesh(np.arange(L+1)-.5,np.arange(51)-.5,np.log10(1+np.maximum(vals,0)),shading='flat',cmap=apc.gradients.viridis.to_mpl_cmap(),vmin=0,vmax=np.log10(1+max(1,vals.max())));ax.set_xlim(-.5,L-.5);ax.set_ylim(49.5,-.5)
 ax.set_xticks(range(L),[labels[l] for l in show]);ax.xaxis.tick_top();ax.xaxis.set_label_position('top');ax.set_xlabel('Causal parameter',labelpad=10)
 human={'expression_u':'U expression','expression_v':'V expression','spotted_category':'Pattern category (legacy name)','optical_cv_1':'1×1 image contrast (constant)'}
 ax.set_yticks(range(50),[f'{i+1:02d}  '+human.get(name,name.replace('_',' ')) for i,name in enumerate(names)],fontsize=8)
 for col,l in enumerate(show):
  for i in range(50):
   if singles[l,i]:ax.plot(col,i,'o',ms=3.5,mfc='white',mec='black',mew=.5)
 cb=fig.colorbar(image,ax=ax,fraction=.04,pad=.04);ticks=[v for v in [0,1,3,10,30,100] if v<=max(1,vals.max())];cb.set_ticks(np.log10(1+np.array(ticks)),labels=list(map(str,ticks)));cb.solids.set_rasterized(False);cb.set_label('LOD (log-spaced color scale)')
 ax.set_title('Single-assay mapping: white dots mark calibrated detection',fontsize=12,pad=48)
 fig.tight_layout();save(fig,'singleton_LOD_heatmap')
 # Small-multiple pair maps; IDs match the singleton figure and catalog.
 cols=['#F2F3F0',str(apc.aegean),str(apc.amber),str(apc.aster)];cmap=ListedColormap(cols)
 fig,axes=plt.subplots(2,3,figsize=(12.8,9.5))
 for ax,l in zip(axes.flat,show):
  mat=np.zeros((50,50))
  for t,(a,b) in enumerate(pair):
   j=50+t;v=2 if joint[l,t] else (1 if hit[l,j] else (3 if singles[l,a] or singles[l,b] else 0));mat[a,b]=mat[b,a]=v
  np.fill_diagonal(mat,np.nan);masked=np.ma.masked_invalid(mat);cm=cmap.copy();cm.set_bad('#D0D0D0')
  ax.pcolormesh(np.arange(51)-.5,np.arange(51)-.5,masked,cmap=cm,vmin=-.5,vmax=3.5,shading='flat');ax.set_aspect('equal');ax.set_xlim(-.5,49.5);ax.set_ylim(-.5,49.5);ax.set(title=f'{labels[l]}: {int(joint[l].sum())} joint-only pairs',xlabel='Assay ID',ylabel='Assay ID');ticks=[0,9,19,29,39,49];ax.set_xticks(ticks,[1,10,20,30,40,50]);ax.set_yticks(ticks,[1,10,20,30,40,50])
 fig.legend(handles=[Patch(color=cols[0],label='Pair not detected; neither alone'),Patch(color=cols[1],label='Pair detected; ≥1 alone'),Patch(color=cols[2],label='Pair detected; neither alone'),Patch(color=cols[3],label='Pair not detected; ≥1 alone')],loc='lower center',ncol=2,frameon=False,fontsize=9)
 fig.suptitle('Which assay combinations recover each locus?',fontsize=16);fig.subplots_adjust(left=.065,right=.98,top=.91,bottom=.12,hspace=.32,wspace=.22);save(fig,'pair_detection_maps')
 # Conditional removal loss, retaining denominators in the data tables.
 fig,axes=plt.subplots(3,1,figsize=(14,7.8),sharex=True)
 for ax,k in zip(axes,[5,10,20]):
  subset=removal[removal.panel_size==k];arr=np.full((L,50),np.nan)
  for row in subset.itertuples():arr[[labels[l] for l in show].index(row.locus),row.assay_id-1]=row.loss_fraction_detected_parents
  cm=apc.gradients.viridis.to_mpl_cmap().copy();cm.set_bad('#D6D6D6');im=ax.pcolormesh(np.arange(51)-.5,np.arange(L+1)-.5,arr,vmin=0,vmax=1,cmap=cm,shading='flat');ax.set_ylim(L-.5,-.5);ax.set_xlim(-.5,49.5)
  ax.set_yticks(range(L),[labels[l] for l in show]);ax.set_ylabel(f'{k}-assay\nparents',fontsize=10)
 axes[-1].set_xticks(range(50),range(1,51),fontsize=7);axes[-1].set_xlabel('Removed assay ID (names in the singleton heatmap and assay catalog)')
 fig.subplots_adjust(right=.87,hspace=.2,bottom=.13,top=.90,left=.08);ca=fig.add_axes([.895,.20,.016,.60]);cb=fig.colorbar(im,cax=ca);cb.solids.set_rasterized(False);cb.set_label('Fraction losing detection among detected parent panels')
 fig.suptitle('Does an assay remain important when other measurements are available?',fontsize=15)
 fig.text(.08,.03,'Gray: no detected parent contexts. Each deletion is recalibrated. Denominators vary by assay and are saved in removal_summary.csv.\nThese are dependent contexts within one population, not independent biological replicates.',fontsize=9,color=apc.forest)
 save(fig,'matched_removal_heatmaps')
 checks={k:read(O/f'{k}_checks.json') for k in ['singletons_pairs','removals']}
 # Verify all matched parent calls reproduce the original pilot exactly.
 old=np.load(Path(q['source'])/'mapping.npz');oldc=read(Path(q['source'])/'protocol.json');oldpv=np.stack([(1+(old['null_maxima']>=v).sum(0))/(len(old['null_maxima'])+1) for v in old['lod'][markers]])
 for i,md in enumerate(p['parent_metadata']):assert np.array_equal(rh[:,i],oldpv[:,md['ordering']-1,md['source_size_index']]<=q['alpha'])
 audit=dict(parent_decisions_match_saved_pilot=True,checks=checks,standalone_tests=50,pair_tests=1225,removal_tests=len(p['children']),population_count=1,genotype_permutations=q['permutations'])
 dump(O/'audit.json',audit)
 view=summary[['locus','standalone_assays','joint_only_pairs','primary_joint_only_survives_family','assay_deletions_losing_full_panel','critical_full_panel_assays']]
 familyview=summary[['locus','family_singletons','family_joint_only_pairs']]
 examplesview=examples[['locus','assay_a','assay_b','a_p','b_p','pair_p','family_pair_p']]
 interpretation=''
 if set(['a','b','mu','Dv']).issubset(set(summary.locus)):
  ss=summary.set_index('locus')
  interpretation=f'<p>In this population, a has {int(ss.loc["a","standalone_assays"])} standalone assay and {int(ss.loc["a","joint_only_pairs"])} joint-only pairs. Dv has {int(ss.loc["Dv","standalone_assays"])} standalone assays and {int(ss.loc["Dv","joint_only_pairs"])} joint-only pairs, of which {int(ss.loc["Dv","primary_joint_only_survives_family"])} survive the stricter search-wide correction. By contrast, b and mu are detectable through {int(ss.loc["b","standalone_assays"])} and {int(ss.loc["mu","standalone_assays"])} individual assay definitions. These are differences in measurement dependence under the current architecture and effect sizes, not intrinsic classifications of the parameters.</p>'
 example=pairs[(pairs.locus=='Dv')&(pairs.assay_a=='mean_u')&(pairs.assay_b=='mean_green')]
 if len(example):
  e=example.iloc[0]
  interpretation+=f'<p>A concrete Dv example is mean U plus bulk green reflectance: individual genome-wide p-values {e.a_p:.3f} and {e.b_p:.3f}, joint p = {e.pair_p:.3f}, and genome-plus-assay-family p = {e.family_pair_p:.3f}. These are association tests, not proof of biochemical interaction. One readout may supply context that helps interpret another.</p>'
 body=f'''<!doctype html><html><head><meta charset="utf-8"><title>Assay specificity, redundancy and complementarity</title><style>body{{font:17px/1.55 system-ui;color:#243c36;max-width:1160px;margin:35px auto;padding:0 24px}}h1,h2{{line-height:1.2}}img{{width:100%}}table{{border-collapse:collapse;font-size:12px;max-width:100%}}td,th{{border:1px solid #ddd;padding:7px;overflow-wrap:anywhere}}a{{color:#276e9a}}.note{{background:#eef4f1;padding:18px}}</style></head><body>
<h1>Assay specificity, redundancy and complementarity</h1>
<p>Same population as the panel-size curve: {escape(q['architecture']['name'])}, n = {q['n']}, {escape(q['scenario'])} assay condition. Six causal loci, each affecting one model parameter. All 50 assay definitions are retained.</p>
<img src="figures/assay_complementarity_summary.svg" alt="Assay sufficiency, joint-only detection, and full-panel deletion">
<h2>Different kinds of measurement dependence</h2>{interpretation}{view.to_html(index=False,border=0)}
<p>“Standalone assays” counts significant single-assay mappings. “Joint-only pairs” counts pairs that detect a locus while neither constituent singleton does. “Survives family” counts those same primary joint-only pairs whose joint association also passes the stricter maximum over all 1,275 singleton/pair scans and the genome. It does not reclassify singleton detection.</p>
<p class="note">Joint-only detection is a threshold-based descriptive result, not a statistical test of synergy or of genetic interaction. This architecture contains independent genetic effects. Correlated measurements can jointly reveal a genetic distinction without genetic epistasis.</p>
<h2>All single assays</h2>
<p><a href="figures/singleton_LOD_heatmap.pdf">Full vector heatmap</a>. White dots denote panel-specific genome-wide detection. Color shows LOD; comparison of raw LODs across trait dimensions is not a calibrated incremental test.</p>
<img src="figures/singleton_LOD_heatmap.svg" alt="Single assays and detected causal loci" style="max-width:800px">
<p>Several measurements detecting the same locus are redundant only with respect to this detection target. They need not encode identical phenotypes or genetic information. Conversely, an assay detecting only one locus is selective across these six loci; that is distinct from that locus depending uniquely on the assay.</p>
<h2>Pairs: relationships between measurements</h2>
<img src="figures/pair_detection_maps.svg" alt="Pairwise detection categories for six loci">
<p>Assay IDs correspond to the singleton figure and <a href="assay_catalog.csv">assay catalog</a>. Pair matrices are symmetric; each unordered pair is counted once. Gray diagonals are not pairs. Purple cells indicate detection lost on combining assays despite a constituent succeeding alone.</p>
<p>Examples below are selected after observing results, ordered by joint LOD within locus; they are illustrations, not an independently validated assay shortlist.</p>{examplesview.round(3).to_html(index=False,border=0)}
<h2>Matched removal: can other measurements compensate?</h2>
<img src="figures/matched_removal_heatmaps.svg" alt="Conditional loss of detection after removing each assay">
<p>Every assay is removed from each saved panel containing it at sizes 5, 10 and 20 (200 sampled panels per size), and from the full panel once. This gives {len(p['children']):,} matched deletions. The remaining measurements and organisms are held fixed; the reduced panel receives its own genome-wide permutation threshold. Color shows loss among parents that already detected the locus. All-context loss rates, gains on removal, LOD changes and denominators are in <a href="removal_summary.csv">removal_summary.csv</a>.</p>
<p>Full-panel deletion is a dependence test for that particular joint regression. A locus failing in the 49-assay panel does not prove it is impossible to recover with every smaller subset excluding the removed assay. Our exhaustive singleton and pair results provide additional, but still incomplete, evidence about alternatives.</p>
<h2>Calibration sensitivity</h2>
<p>Primary discovery is separately genome-wide calibrated for each panel using 999 shared genotype-row permutations and p = (1 + exceedances)/1000 ≤ 0.05. The original panel-size bank and matched parent calls agree exactly. The primary analysis does not correct across the many alternative assays or pairs.</p>
<p>The following stricter sensitivity reclassifies BOTH singletons and pairs using one genome-and-assay-family threshold. It can change the definition of “joint-only” by making previously detectable singletons nonsignificant. Therefore it should not be confused with the survival counts above.</p>{familyview.to_html(index=False,border=0)}
<p>Permutation calibration is finite near p = 0.05. No independent population validation or strong family-wise error guarantee under arbitrary alternatives is claimed. Deletion comparisons are exploratory and not adjusted across all removals. Threshold crossings alone do not quantify conditional mutual information or prove an assay is biologically necessary.</p>
<h2>Scope and reuse</h2>
<p>Expression U and V are model production-driver proxies, not realistic gene-specific expression assays. The limited scenario modifies the 13 extension measurements; the original 37 retain their frozen noise/definitions. Explicit controls and exact redundancies remain in the pool, so the assay counts are not counts of independent laboratory modalities. Findings are conditional on this particular architecture, sample and inference procedure.</p>
<p><a href="README.txt">Methods and reuse instructions</a> · <a href="figures/assay_complementarity_summary.pdf">Summary PDF</a> · <a href="locus_summary.csv">Locus summary</a> · <a href="singleton_tests.csv">Singleton tests</a> · <a href="pair_tests.csv">All pair tests</a> · <a href="full_panel_deletions.csv">Full-panel removals</a> · <a href="audit.json">Numerical checks</a></p>
</body></html>'''
 (O/'report.html').write_text(body)
 (O/'RESULTS.txt').write_text('Assay complementarity pilot, same n250 population\n\n'+view.to_string(index=False)+'\n\nFamily-calibrated reclassification:\n'+familyview.to_string(index=False)+'\n\nDescriptive one-population findings, not validated synergy or universal necessity.\n')
 print(view.to_string(index=False));print(familyview.to_string(index=False));print('TOP PAIRS');print(examplesview.head(10).to_string(index=False))
if __name__=='__main__':main()
