import os
os.environ['MPLCONFIGDIR']='/tmp/patternqtl-mpl'
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import arcadia_pycolor as apc
apc.mpl.setup(font_dirpath='/Users/ryanyork/Library/Fonts')
plt.rcParams.update({'font.family':'Atkinson Hyperlegible Next','font.size':15,'axes.labelsize':15,'xtick.labelsize':14.5,'ytick.labelsize':14.5,'svg.fonttype':'none','pdf.fonttype':42,'pdf.compression':9,'axes.linewidth':.75})
O=Path(__file__).parent;BG='#FCF8F3';gray='#8F8885';blue='#5088C5';purple='#7A77AB';orange='#F28360';teal='#3B9886'
def read(p):return list(csv.DictReader(open(p)))
def f(r,k):return float(r[k])
fig=plt.figure(figsize=(1000/72,1260/72),facecolor=BG)
def title(letter,t,sub,x,y):
 fig.text(x,y,letter,fontsize=38,color='#B9AFA7',va='top')
 fig.text(x+.055,y-.008,t,fontsize=17,weight='semibold',va='top')
 fig.text(x+.055,y-.034,sub,fontsize=13,va='top',color='#484B50')
def ax(rect):
 a=fig.add_axes(rect,facecolor=BG);a.spines[['top','right']].set_visible(False);a.tick_params(length=5,width=.75);return a
def numeric(a):
 for t in a.get_xticklabels()+a.get_yticklabels():t.set_fontfamily('Atkinson Hyperlegible Mono')
title('A','Larger panels improve recovery','12 architectures · 2 populations each · n = 250',.03,.98)
a=ax([.10,.735,.35,.18]);data=read('outputs/panel-recovery-validation/family_curves.csv')
for fam,col,lab in [('independent',blue,'Independent effects'),('dense_pleiotropy',purple,'Dense pleiotropy'),('sparse_dominance',orange,'Sparse + dominance'),('mixed_interaction',teal,'Mixed + interactions')]:
 rs=[r for r in data if r['family']==fam]
 if not rs:continue
 a.plot([f(r,'size') for r in rs],[100*f(r,'recovery') for r in rs],color=col,lw=2,label=lab)
a.set(xlim=(1,50),ylim=(0,104),xticks=[1,10,20,30,40,50],yticks=[0,25,50,75,100],xlabel='Number of measurements',ylabel='Causal loci recovered (%)');a.legend(frameon=False,fontsize=12,loc='lower right');numeric(a)
title('B','A reference reveals hidden variation','Pilot population · colored by $D_v$ genotype',.52,.98)
rs=[r for r in read('outputs/dv-complementarity-mechanism/saved_points.csv') if r['architecture']=='independent_1' and r['replicate']=='0']
for j,(key,lab) in enumerate([('green','Green reflectance'),('residual','Adjusted reflectance')]):
 a=ax([.59+j*.21,.735,.15,.18])
 for g,col in enumerate([blue,orange,purple]):
  rr=[r for r in rs if int(r['genotype'])==g];a.scatter([f(r,'U') for r in rr],[f(r,key) for r in rr],s=10,c=col,alpha=.75,rasterized=True,label=['AA','AB','BB'][g])
 a.set(xlabel='Mean U',ylabel=lab);a.locator_params(axis='both',nbins=3);numeric(a)
 if j==1:a.legend(frameon=False,fontsize=12,loc='upper center',bbox_to_anchor=(.45,-.27),ncol=3,handletextpad=.2,columnspacing=.6)
title('C','Adjustment suppresses background','Controlled developmental parameter interventions',.03,.64)
a=ax([.10,.405,.35,.17]);rs=read('outputs/dv-complementarity-mechanism/parameter_response_summary.csv');order=['b','mu','Dv','Du','k','a'];rat=[f(next(r for r in rs if r['parameter']==p),'absolute_response_ratio') for p in order]
a.bar(range(6),rat,color=[gray,gray,purple,gray,gray,gray],width=.65);a.axhline(1,color=gray,lw=1,ls=':');a.set(xticks=range(6),xticklabels=['b','μ','$D_v$','$D_u$','k','a'],ylabel='Response retained\n(adjusted / green)',ylim=(0,1.2));numeric(a)
title('D','The benefit transfers to new populations','10 fresh populations · n = 250 · fixed adjustment',.52,.64)
a=ax([.59,.405,.35,.17]);rs=read('outputs/dv-complementarity-mechanism/primary_summary.csv');tests=['U','green','joint','residual'];cols=[gray,gray,blue,purple]
for j,t in enumerate(tests):
 r=next(r for r in rs if r['test']==t);v=f(r,'detections')/10
 a.bar(j,v,color=cols[j],width=.6);a.errorbar(j,v,yerr=[[v-f(r,'Wilson_low')],[f(r,'Wilson_high')-v]],color='#484B50',capsize=3,fmt='none',lw=1);a.text(j,v+.05,f"{int(f(r,'detections'))}/10",ha='center',fontsize=14.5,fontfamily='Atkinson Hyperlegible Mono')
a.set(ylim=(0,1.08),yticks=[0,.5,1],xticks=range(4),xticklabels=['Mean U','Green','Joint\npair','Fixed\nadjustment'],ylabel='$D_v$ detection frequency');numeric(a)
for letter,t,sub,x in [('E','Biological background limits the benefit','20 matched population sets · n = 250',.03),('F','Reference noise erodes the benefit','Same baseline populations · separate calibration',.52)]:title(letter,t,sub,x,.32)
for j,(file,key,xlabel) in enumerate([('background_summary.csv','scale','b and μ genetic-effect multiplier'),('noise_summary.csv','noise','Mean-U error SD / pilot mean-U SD')]):
 a=ax([.10+j*.49,.09,.35,.17]);rs=read('outputs/dv-masking-intervention/'+file)
 for t,c,l in [('green',gray,'Green alone'),('joint',blue,'Joint pair'),('residual',purple,'Fixed adjustment')]:
  rr=sorted([r for r in rs if r['test']==t],key=lambda r:f(r,key));a.plot([f(r,key) for r in rr],[f(r,'rate') for r in rr],color=c,lw=2,marker='o',ms=4,label=l)
 a.set(ylim=(-.03,1.05),yticks=[0,.5,1],xlabel=xlabel,ylabel='$D_v$ detection frequency');numeric(a)
 if j==0:a.set_xticks([0,.5,1,2])
 else:a.set_xlim(0,1);a.set_xticks([0,.25,.5,1])
 if j==1:a.legend(frameon=False,fontsize=13,loc='upper right')
fig.text(.03,.025,'Detection uses permutation-calibrated tests; correction families differ between studies. D: pointwise 95% Wilson intervals.',fontsize=12,color='#484B50')
for ext in ['png','svg','pdf']:fig.savefig(O/f'section3_complementarity_draft.{ext}',dpi=220,facecolor=BG)
apc.mpl._fix_svg_fonts_for_illustrator(O/'section3_complementarity_draft.svg')
