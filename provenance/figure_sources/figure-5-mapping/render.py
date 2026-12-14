import os
os.environ['MPLCONFIGDIR']='/tmp/patternqtl-mpl'
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm,to_rgba
import arcadia_pycolor as apc
apc.mpl.setup(font_dirpath='/Users/ryanyork/Library/Fonts')
plt.rcParams.update({'font.family':'Atkinson Hyperlegible Next','svg.fonttype':'none','pdf.fonttype':42,'font.size':12})
O=Path(__file__).parent;bg='#FCF8F3'
def read(p):return list(csv.DictReader(open(p)))
cats=read('outputs/measurement-variance-50/category_assignments.csv');groups=['Bulk biochemical assays','Optical imaging & spectroscopy','Quantitative fluorescence microscopy','Time-lapse microscopy','Reaction-sensitive biosensors','Perturbation-response assays'];cs=[c for g in groups for c in cats if c['category']==g]
labels={r['measurement']:r['label'] for r in read('outputs/figure-4-measurement-distributions/distribution_summary.csv')}
raw={(r['measurement'],r['locus']):r for r in read('outputs/extended-measurement-pilot/causal_mapping.csv')};loci=['a','b','Du','Dv','k','mu'];lt=['a','b',r'$D_U$',r'$D_V$','k','μ'];M=np.full((50,6),np.nan);S=np.zeros((50,6),bool)
for i,c in enumerate(cs):
 key=c['measurement'];key=key if (key,'a') in raw else 'ideal_'+key
 for j,l in enumerate(loci):
  r=raw.get((key,l))
  if r and r['lod']:M[i,j]=float(r['lod']);S[i,j]=r['joint_significant']=='True'
assert S.sum(0).tolist()==[32,24,40,37,6,11],S.sum(0)
assert np.isfinite(M).sum()==294
f=plt.figure(figsize=(20,18),facecolor=bg)
f.text(.03,.972,'Measurement choice changes which genetic effects are recovered',fontsize=24,weight='medium')
f.text(.03,.946,'Benchmark population and 20 replicate populations · 50 measurements · endpoint t = 120',fontsize=14)
def title(letter,s,x,y):f.text(x,y,letter,fontsize=28,color='#B9AFA7');f.text(x+.028,y+.002,s,fontsize=17,weight='medium')
title('A','Association profiles in the same population',.025,.903)
a=f.add_axes([.235,.135,.225,.735]);cm=apc.gradients.viridis.to_mpl_cmap();cm.set_bad('#E1DBD4');im=a.imshow(M,aspect='auto',cmap=cm,norm=LogNorm(.02,700),interpolation='nearest');a.set_yticks(range(50),[f"{int(c['order']):02d}  {labels[c['measurement']]}" for c in cs],fontsize=9);a.set_xticks(range(6),lt,fontsize=14);a.tick_params(axis='y',length=0,pad=23);a.tick_params(axis='x',length=0);a.set_xlabel('Locus affecting parameter',labelpad=10)
y,x=np.where(S);a.scatter(x,y,s=12,facecolors='white',edgecolors='#222222',linewidths=.35)
for j,v in enumerate(S.sum(0)):a.text(j,-1.35,str(v),ha='center',fontsize=12,fontfamily='Atkinson Hyperlegible Mono')
a.text(2.5,-2.5,'Measurements detecting each locus',ha='center',fontsize=10)
strip=f.add_axes([.224,.135,.005,.735]);strip.imshow(np.array([to_rgba(c['color']) for c in cs])[:,None,:],aspect='auto');strip.axis('off')
bars=f.add_axes([.47,.135,.065,.735]);bars.barh(range(50),S.sum(1),color=[c['color'] for c in cs],height=.76);bars.set_ylim(49.5,-.5);bars.set_xlim(0,6);bars.set_xticks([0,3,6]);bars.set_yticks([]);bars.set_xlabel('Loci\ndetected',fontsize=11)
for ax in [a,bars]:
 for sp in ax.spines.values():sp.set_visible(False)
start=0
for g in groups:
 if start:a.axhline(start-.5,color=bg,lw=2)
 start+=sum(c['category']==g for c in cs)
cax=f.add_axes([.235,.075,.225,.012]);cb=f.colorbar(im,cax=cax,orientation='horizontal',ticks=[.03,.1,1,5.34,10,100,657]);cb.ax.set_xticklabels(['.03','.1','1','5.34','10','100','657'],fontsize=9);cb.set_label('LOD (logarithmic color scale)',fontsize=11)
f.text(.235,.027,'Dot: adjusted p ≤ 0.05\nGray: constant measurement; LOD not estimable',fontsize=10)
# B
rx=.625;rw=.34
title('B','Evidence differs among loci and measurements',.58,.903)
b=f.add_axes([rx,.66,rw,.20],facecolor=bg);rng=np.random.default_rng(7)
for j in range(6):
 valid=np.isfinite(M[:,j]);vals=M[valid,j];b.scatter(j+rng.uniform(-.19,.19,len(vals)),vals,c=np.array([c['color'] for c in cs])[valid],s=15,alpha=.75,edgecolors='none');q=np.quantile(vals,[.25,.5,.75]);b.plot([j,j],[q[0],q[2]],c='black',lw=2);b.plot([j-.13,j+.13],[q[1],q[1]],c='black',lw=2)
b.set_yscale('log');b.set_ylim(.015,1800);b.set_xticks(range(6),lt);b.set_ylabel('LOD');b.axhline(5.3406117,c='#555555',ls='--',lw=1);b.text(5.55,5.34,'5.34',ha='right',va='bottom',fontsize=10)
for name,l,label,offset in [('expression_u','a','U production reference',(12,8)),('joint_U2V','k','Mean U²V',(10,6)),('mean_green','k','Green reflectance',(12,4))]:
 i=next(i for i,c in enumerate(cs) if c['measurement']==name);j=loci.index(l);b.scatter(j,M[i,j],s=28,fc='white',ec='black',zorder=5);b.annotate(label,(j,M[i,j]),xytext=offset,textcoords='offset points',fontsize=10)
b.text(.01,-.22,'One point per measurement; black marks show median and IQR.',transform=b.transAxes,fontsize=10)
# C
summ=read('outputs/measurement-recovery-replicate-variability/measurement_summary.csv');sizes=[100,250,500,1000];sel=['mean_v','u_cv','joint_U2V'];colors=['#5088C5','#3B9886','#7A77AB'];names=['Mean V','U contrast','Mean U²V']
title('C','Larger populations increase discovery yield',.58,.575)
cax=f.add_axes([rx,.355,rw,.18],facecolor=bg)
for c in cs:
 rs=[next(r for r in summ if r['measurement']==c['measurement'] and int(r['n'])==n) for n in sizes];cax.plot(sizes,[float(r['mean_recovered']) for r in rs],color='#D4CEC6',lw=.8,zorder=1)
for key,col,name in zip(sel,colors,names):
 rs=[next(r for r in summ if r['measurement']==key and int(r['n'])==n) for n in sizes];cax.errorbar(sizes,[float(r['mean_recovered']) for r in rs],yerr=[float(r['sd_recovered']) for r in rs],c=col,label=name,marker='o',ms=4,lw=1.8,capsize=3)
cax.plot(sizes,[np.mean([float(r['mean_recovered']) for r in summ if int(r['n'])==n]) for n in sizes],c='black',ls='--',label='Panel average',lw=2);cax.set(ylim=(-.1,6.6),xticks=sizes,yticks=[0,2,4,6],ylabel='Causal loci recovered');cax.legend(fontsize=10,ncol=2,loc='upper left');cax.set_xlabel('Individuals per population');cax.text(.01,-.29,'Highlighted curves: mean ± between-population SD (20 populations).',transform=cax.transAxes,fontsize=10)
# D
rep=read('outputs/lod-reproducibility/replicate_lod.csv')
title('D','Measurement differences persist with sample size',.58,.265)
d=f.add_axes([rx,.085,rw,.14],facecolor=bg)
for key,col,name,shift in [('joint_U2V','#7A77AB','Mean U²V',-8),('mean_green','#3B9886','Green reflectance',8)]:
 med=[];q1=[];q3=[]
 for n in sizes:
  vals=np.array([float(r['lod']) for r in rep if r['measurement']==key and r['locus']=='k' and int(r['n'])==n]);d.scatter(n+shift+rng.uniform(-13,13,len(vals)),vals,s=10,c=col,alpha=.3,edgecolors='none');q=np.quantile(vals,[.25,.5,.75]);q1.append(q[0]);med.append(q[1]);q3.append(q[2])
 d.plot(sizes,med,c=col,marker='o',ms=4,label=name);d.fill_between(sizes,q1,q3,color=col,alpha=.17)
d.set_yscale('symlog',linthresh=1);d.set(xticks=sizes,yticks=[0,1,10,50],ylabel='LOD at k',xlabel='Individuals per population');d.set_yticklabels(['0','1','10','50']);d.legend(fontsize=10,loc='upper left');f.text(.625,.025,'Points: populations; lines and bands: median and IQR.\nLOD axis is linear below 1 and logarithmic above 1.',fontsize=10)
for ax in [b,cax,d]:
 for sp in ['top','right']:ax.spines[sp].set_visible(False)
 ax.tick_params(labelsize=11)
f.text(.03,.005,'A–B: benchmark endpoint calibration. C–D: replicate calibration spans markers, measurements, and developmental ages.',fontsize=11)
for ext in ['png','pdf','svg']:f.savefig(O/f'figure_5_mapping.{ext}',dpi=200,facecolor=bg)
apc.mpl._fix_svg_fonts_for_illustrator(str(O/'figure_5_mapping.svg'))
(O/'caption.txt').write_text('Figure 5. Measurement choice changes genetic discovery. (A) Benchmark LOD scores for 50 measurements and six causal loci in the same 1,000-individual population. Rows follow Figure 4; colors in the row strip and marginal bars indicate assay category. White dots mark permutation-adjusted p ≤ 0.05; marginal counts show recovered loci per measurement and detecting measurements per locus. Constant 1×1 contrast is not estimable. (B) LOD distributions across 49 estimable measurements; black marks show median and interquartile range. The dashed line is the benchmark threshold, approximately 5.34. (C) Mean recovered loci across 20 independent populations with nested samples of 100, 250, 500, and 1,000 individuals. Gray curves show all measurements; highlighted curves include between-population SD. The black dashed curve is the average across all 50 measurements. (D) Replicate association evidence at k for mean U²V and green reflectance; points show individual populations, lines medians, and bands interquartile ranges. The LOD axis is linear below 1 and logarithmic above 1. Benchmark calibration (A–B) uses the original expanded endpoint observer family; replicate calibration (C–D) spans markers, 50 measurements, and 25 developmental ages. Thus the benchmark threshold is not applied to the replicate results.\n')
