import os
os.environ['MPLCONFIGDIR']='/tmp/patternqtl-mpl'
from pathlib import Path
import csv,json,warnings
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager,FontProperties
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
O=Path(__file__).resolve().parent;root=O.parent.parent;src=root/'outputs/panel-size-development-50/populations'
defs=list(csv.DictReader(open(root/'outputs/measurement-variance-50/category_assignments.csv')));sizes=np.array([100,250,500,1000]);loci=['a','b','Du','Dv','k','mu'];L=np.empty((4,20,50,6));P=L.copy();threshold=np.empty((4,20))
for s,n in enumerate(sizes):
 for p in range(20):
  with np.load(src/f'mapping_{p+1:02}_n{n}.npz') as z:
   assert z['available'][-1].all();L[s,p]=z['causal_lod'][-1];P[s,p]=z['causal_adjusted_p'][-1]
   # 999 permutations: reject at <=49 exceedances; strict comparison to 950th sorted maximum (ties require exact p).
   threshold[s,p]=np.sort(z['permutation_maxima'])[949]
assert np.isfinite(L).all() and np.all(L>=0);assert np.all(L[:,:,19]==0)
# Stored zero for constant image contrast is a computational placeholder, not an estimable association.
L[:,:,19]=np.nan;N=L/sizes[:,None,None,None]
with warnings.catch_warnings():
 warnings.simplefilter('ignore')
 q=np.nanquantile(L,[.25,.5,.75],axis=1);qn=np.nanquantile(N,[.25,.5,.75],axis=1);sd=np.nanstd(L,axis=1,ddof=1)
iqr=q[2]-q[0];niqr=qn[2]-qn[0];valid=np.arange(50)!=19
freq=(P<=.05).mean(1)
def csvout(name,headers,rows):
 with open(O/name,'w') as f:w=csv.writer(f);w.writerow(headers);w.writerows(rows)
csvout('lod_summary.csv',['n','id','measurement','category','locus','estimable','median_lod','q25_lod','q75_lod','iqr_lod','sd_lod','median_lod_per_individual','iqr_lod_per_individual','detection_frequency'],[[n,j+1,r['measurement'],r['category'],l,j!=19,q[1,s,j,k],q[0,s,j,k],q[2,s,j,k],iqr[s,j,k],sd[s,j,k],qn[1,s,j,k],niqr[s,j,k],freq[s,j,k]] for s,n in enumerate(sizes) for j,r in enumerate(defs) for k,l in enumerate(loci)])
csvout('replicate_lod.csv',['n','population','id','measurement','locus','lod','lod_per_individual','adjusted_p'],[[n,p+1,j+1,r['measurement'],l,L[s,p,j,k],N[s,p,j,k],P[s,p,j,k]] for s,n in enumerate(sizes) for p in range(20) for j,r in enumerate(defs) for k,l in enumerate(loci)])
summary=[]
for s,n in enumerate(sizes):summary.append(dict(n=int(n),median_pair_median_lod=float(np.nanmedian(q[1,s])),median_pair_iqr=float(np.nanmedian(iqr[s])),median_pair_normalized_iqr=float(np.nanmedian(niqr[s])),threshold_median=float(np.median(threshold[s])),threshold_range=[float(threshold[s].min()),float(threshold[s].max())]))
rawchange=iqr[-1,valid]-iqr[0,valid];normchange=niqr[-1,valid]-niqr[0,valid]
result=dict(by_size=summary,pairs=294,raw_iqr_increased=int((rawchange>0).sum()),normalized_iqr_decreased=int((normchange<0).sum()),normalized_iqr_median_percent_reduction=100*(1-float(np.nanmedian(niqr[-1]))/float(np.nanmedian(niqr[0]))))
# Paired population bootstrap for aggregate normalized-spread contrast, retaining all measurements and loci together.
rng=np.random.default_rng(20261204);bs=[]
for b in range(2000):
 ix=rng.integers(0,20,20);ends=N[[0,-1]][:,ix][:,:,valid,:];qq=np.quantile(ends,[.25,.75],axis=1);sp=np.median(qq[1]-qq[0],axis=(1,2));bs.append(sp[1]-sp[0])
result['normalized_iqr_difference_bootstrap_ci']=np.quantile(bs,[.025,.975]).tolist()
(O/'summary.json').write_text(json.dumps(result,indent=2))
font={}
for k,n in [('reg','SuisseIntl-Regular.otf'),('semi','SuisseIntl-SemiBold.otf'),('mono','SuisseIntlMono-Regular.otf')]:
 f='/Users/ryanyork/Library/Fonts/'+n;fontManager.addfont(f);font[k]=FontProperties(fname=f)
plt.rcParams.update({'font.family':font['reg'].get_name(),'font.size':11,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
cats=list(dict.fromkeys(r['category'] for r in defs));colors={c:next(r['color'] for r in defs if r['category']==c) for c in cats};x=np.arange(4)
def axstyle(ax):
 ax.set_xticks(x,[str(n) for n in sizes]);ax.grid(axis='y',color='#E3E8E5',lw=.6);ax.set_axisbelow(True)
 for t in ax.get_xticklabels()+ax.get_yticklabels():t.set_fontproperties(font['mono'])
def save(fig,name):
 for ext in ['png','svg','pdf']:fig.savefig(O/f'{name}.{ext}',dpi=160,facecolor='white')
 plt.close(fig)
for normalized in [False,True]:
 med=qn[1] if normalized else q[1]
 fig,axs=plt.subplots(2,3,figsize=(16,10));fig.subplots_adjust(left=.07,right=.98,top=.84,bottom=.19,hspace=.32,wspace=.23)
 for k,ax in enumerate(axs.flat):
  for j,r in enumerate(defs):
   if j!=19:ax.plot(x,med[:,j,k],color=r['color'],alpha=.65,lw=1.1,marker='o',ms=2.5)
  axstyle(ax);ax.set_yscale('symlog',linthresh=.001 if normalized else 1);ax.set_ylim(0,1 if normalized else 1000);ax.set_title(loci[k],loc='left',fontproperties=font['semi']);ax.set_xlabel('Individuals per population')
  if k%3==0:ax.set_ylabel('Median LOD / n' if normalized else 'Median LOD')
  if not normalized:ax.plot(x,np.median(threshold,axis=1),'k--',lw=1.2)
 fig.suptitle('Association evidence per individual' if normalized else 'Association evidence across population sizes',fontsize=22,fontproperties=font['semi'],x=.07,ha='left')
 fig.text(.07,.9,'Each line is one measurement; panels show causal loci. Medians across 20 populations at t = 120.',fontsize=12)
 fig.legend(handles=[Line2D([0],[0],color=colors[c],lw=3,label=c) for c in cats],loc='lower center',bbox_to_anchor=(.53,.06),ncol=3,frameon=False,fontsize=10)
 fig.text(.07,.015,('LOD/n is descriptive, not an effect-size estimate. ' if normalized else 'Dashed: median permutation threshold (each population has its own). ')+ '\n49 estimable measurements; constant 1×1 contrast is excluded. Nonlinear y-axis; ideal extensions; nested samples.',fontsize=10,color='#52665F')
 save(fig,'median_lod_per_individual' if normalized else 'median_lod_by_locus')
# Detailed reproducibility atlas: six locus pages for raw scores, then six for normalized scores.
with PdfPages(O/'all50_lod_reproducibility_atlas.pdf') as pdf:
 for norm in [False,True]:
  qq=qn if norm else q
  for k,l in enumerate(loci):
   fig,axs=plt.subplots(10,5,figsize=(17,23));fig.subplots_adjust(left=.06,right=.98,top=.94,bottom=.045,hspace=.85,wspace=.3)
   for j,(ax,r) in enumerate(zip(axs.flat,defs)):
    axstyle(ax);ax.tick_params(labelsize=7);ax.set_title(f"{j+1:02} {r['label'].replace(' (optical threshold; legacy ID)','')}",loc='left',fontsize=8,color=r['color'])
    if j==19:ax.text(.5,.5,'Constant: LOD undefined',transform=ax.transAxes,ha='center',fontsize=8);ax.set_ylim(0,1);continue
    ax.plot(x,qq[1,:,j,k],color=r['color'],marker='o',ms=3,lw=1.2);ax.fill_between(x,qq[0,:,j,k],qq[2,:,j,k],color=r['color'],alpha=.25)
    if not norm:ax.plot(x,np.median(threshold,axis=1),'k--',lw=.7)
    ax.set_ylim(bottom=0)
   fig.suptitle(f'{l}: '+('LOD per individual' if norm else 'LOD')+' across replicate populations',fontsize=21,x=.06,ha='left',fontproperties=font['semi'])
   fig.text(.06,.96,'Lines: median; shading: interquartile range across 20 populations. Individual y-axis scales; all 50 measurements shown.',fontsize=11)
   fig.text(.06,.015,'x: individuals per population. t = 120; nested samples; ideal extensions. '+('LOD/n is not an effect-size estimate.' if norm else 'Dashed: median search-family threshold; exact detection uses population-specific adjusted p.'),fontsize=10)
   pdf.savefig(fig)
   if not norm and l=='k':fig.savefig(O/'k_all50_median_iqr.png',dpi=150)
   plt.close(fig)
# Spread heatmaps, six loci, all measurements, common log color scale.
for norm in [False,True]:
 a=niqr if norm else iqr;positive=a[np.isfinite(a)&(a>0)]
 fig,axs=plt.subplots(1,6,figsize=(19,19),sharey=True);fig.subplots_adjust(left=.25,right=.94,top=.94,bottom=.1,wspace=.13)
 cmap=plt.get_cmap('viridis').copy();cmap.set_bad('#EEEEEE')
 for k,ax in enumerate(axs):
  im=ax.imshow(np.ma.masked_invalid(a[:,:,k].T),aspect='auto',cmap=cmap,norm=LogNorm(vmin=positive.min(),vmax=positive.max()));ax.set_xticks(x,sizes,rotation=90);ax.set_title(loci[k],fontproperties=font['semi']);ax.tick_params(axis='y',length=0)
 axs[0].set_yticks(range(50),[f"{j+1:02} {r['label'].replace(' (optical threshold; legacy ID)','')}" for j,r in enumerate(defs)],fontsize=9)
 for t,r in zip(axs[0].get_yticklabels(),defs):t.set_color(r['color'])
 cb=fig.colorbar(im,ax=list(axs),orientation='horizontal',fraction=.025,pad=.065);cb.set_label('Between-population IQR of LOD/n (log color scale)' if norm else 'Between-population IQR of LOD (log color scale)')
 fig.suptitle('Between-population variability in '+('LOD per individual' if norm else 'LOD'),fontsize=22,fontproperties=font['semi']);fig.text(.25,.02,'Columns within each locus: n = 100, 250, 500, 1,000. Grey: constant control (undefined LOD).\n20 populations; endpoint t = 120; each IQR calculated within one measurement–locus pair.',fontsize=11)
 save(fig,'normalized_lod_iqr_heatmap' if norm else 'lod_iqr_heatmap')
print(json.dumps(result,indent=2))
for j,k in [(3,4),(37,4),(10,4),(4,2)]:print(defs[j]['measurement'],loci[k],[(int(n),q[:,s,j,k].tolist(),freq[s,j,k]) for s,n in enumerate(sizes)])
