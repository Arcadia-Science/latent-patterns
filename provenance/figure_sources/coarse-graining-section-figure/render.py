import os
os.environ['MPLCONFIGDIR']='/tmp/patternqtl-mpl'
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import arcadia_pycolor as apc
apc.mpl.setup(font_dirpath='/Users/ryanyork/Library/Fonts')
plt.rcParams.update({'font.family':'Atkinson Hyperlegible Next','font.size':15,'axes.labelsize':15,'axes.labelweight':'medium','xtick.labelsize':14.5,'ytick.labelsize':14.5,'svg.fonttype':'none','pdf.fonttype':42,'pdf.compression':9,'axes.linewidth':.75})
O=Path(__file__).parent;E=Path('/Users/ryanyork/Desktop/2026-patternqtl/evidence');bg='#FCF8F3';gray='#B9AFA7';ink='#484B50';colors={'b':'#F28360','k':'#7A77AB','Du':'#5088C5','Dv':'#3B9886'};labels={'b':'b','k':'k','Du':r'$D_u$','Dv':r'$D_v$'}
def read(p):return list(csv.DictReader(open(p)))
fig=plt.figure(figsize=(1000/72,1000/72),facecolor=bg)
for L,x,y in [('A',.03,.97),('B',.52,.97),('C',.03,.51),('D',.52,.51)]:fig.text(x,y,L,fontsize=38,color=gray,va='top')
def axes(rect):
 a=fig.add_axes(rect,facecolor=bg);a.spines[['top','right']].set_visible(False);a.tick_params(length=5,width=.75);return a
z=np.load('outputs/turing-qtl/data/spatial_fields.npz');i=list(z['individual_ids']).index('F2_0346');U,V=z['fields'][i,-1].astype(float);mask=z['mask'];native=U**2*V;cm=LinearSegmentedColormap.from_list('moment',[bg,'#7A77AB'])
fig.text(.075,.90,'Average U and V within blocks,\nthen compute the nonlinear product',fontsize=17,weight='semibold',va='top',linespacing=1.15)
for j,w in enumerate([1,5,40]):
 u=U.copy();v=V.copy()
 for y in range(0,40,w):
  for x in range(0,40,w):
   sl=np.s_[y:y+w,x:x+w];m=mask[sl]
   if m.any():u[sl]=u[sl][m].mean();v[sl]=v[sl][m].mean()
 a=fig.add_axes([.075+j*.135,.69,.115,.115]);a.imshow(np.where(mask,u*u*v,np.nan),cmap=cm,vmin=0,vmax=native[mask].max(),interpolation='nearest');a.axis('off');a.text(.5,-.15,str(w),transform=a.transAxes,ha='center',fontsize=14.5,fontfamily='Atkinson Hyperlegible Mono')
fig.text(.265,.635,'Block width (native pixels)',ha='center',fontsize=15)
fig.text(.075,.59,'Product then average: preserves mean U²V\nAverage then product: omits within-block variation',fontsize=15,linespacing=1.2)
rs=read(E/'k-measurement-mechanism/recovery_summary.csv');widths=[1,2,4,5,8,10,20,40]
a=axes([.62,.62,.32,.28])
for p in colors:
 yy=[100*float(next(r for r in rs if r['measurement']==f'block_{w}' and r['locus']==p)['rate']) for w in widths];a.plot(widths,yy,lw=2,marker='o',ms=4,color=colors[p],label=labels[p])
a.set(xscale='log',xticks=widths,xticklabels=widths,ylim=(-3,105),yticks=[0,25,50,75,100],ylabel='Populations detecting locus (%)',xlabel='Block width (native pixels)');a.legend(frameon=False,ncol=4,fontsize=15,loc='upper center',bbox_to_anchor=(.5,-.25),handlelength=1.1,columnspacing=1)
a=axes([.13,.16,.32,.28]);rs=read(E/'k-measurement-mechanism/coefficient_decomposition_summary.csv');terms=[('native_mean',1,'Native',gray),('variance_mean',-1,'− variance term','#F28360'),('covariance_mean',-1,'− covariance term','#5088C5'),('coarse_mean',1,'Coarse','#7A77AB')]
for j,(key,sign,lab,col) in enumerate(terms):
 vals=[sign*float(next(r for r in rs if r['locus']==p and r['effect']=='additive' and r['block_width']=='5')[key]) for p in ['Du','Dv']];a.bar(np.arange(2)+(j-1.5)*.18,vals,width=.16,color=col,label=lab)
a.axhline(0,color=ink,lw=.75);a.set(xticks=[0,1],xticklabels=[r'$D_u$',r'$D_v$'],ylabel='Additive effect on measurement',ylim=(-.12,.16));a.legend(frameon=False,fontsize=15,loc='upper center',bbox_to_anchor=(.5,-.13),ncol=2,columnspacing=.8,handlelength=1)
fig.text(.29,.465,'Block width 5',ha='center',fontsize=15)
rs=read(E/'coarse-graining/parameter_recovery.csv');a=axes([.62,.16,.32,.28])
for p in colors:
 yy=[float(next(r for r in rs if r['model']=='phenotype' and r['parameter']==p and r['width']==str(w))['r2']) for w in widths];a.plot(widths,yy,lw=2,marker='o',ms=4,color=colors[p],label=labels[p])
a.set(xscale='log',xticks=widths,xticklabels=widths,ylim=(0,1.02),yticks=[0,.25,.5,.75,1],ylabel='Held-out parameter prediction R²',xlabel='Block width (native pixels)');fig.text(.78,.465,'14-feature panel · phenotype only',ha='center',fontsize=15)
for a in fig.axes:
 for t in a.get_xticklabels()+a.get_yticklabels():
  if any(c.isdigit() for c in t.get_text()):t.set_fontfamily('Atkinson Hyperlegible Mono')
for ext in ['png','svg','pdf']:fig.savefig(O/f'Fig_Coarse-graining_Artboard1.{ext}',dpi=300,facecolor=bg)
