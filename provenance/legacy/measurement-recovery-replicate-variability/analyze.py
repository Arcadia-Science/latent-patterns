import os
os.environ['MPLCONFIGDIR']='/tmp/patternqtl-mpl'
from pathlib import Path
import numpy as np,csv,json,hashlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager,FontProperties
from matplotlib.lines import Line2D
O=Path(__file__).resolve().parent; root=O.parent.parent; source=root/'outputs/panel-size-development-50/populations'
defs=list(csv.DictReader(open(root/'outputs/measurement-variance-50/category_assignments.csv')))
sizes=[100,250,500,1000];loci=['a','b','Du','Dv','k','mu'];D=np.empty((4,20,50,6),bool);manifest=[]
for si,n in enumerate(sizes):
 for pi in range(20):
  f=source/f'mapping_{pi+1:02}_n{n}.npz'
  with np.load(f) as z:
   assert z['available'][-1].all(); p=z['causal_adjusted_p'][-1];assert p.shape==(50,6)
   D[si,pi]=p<=.05
   if si==0:pass
   else:
    with np.load(source/f'mapping_{pi+1:02}_n{sizes[si-1]}.npz') as prev:assert set(prev['selected_indices']).issubset(z['selected_indices'])
  manifest.append(dict(file=str(f),sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
C=D.sum(-1);mean=C.mean(1);sd=C.std(1,ddof=1);var=sd**2;freq=D.mean(1)
assert not C[:,:,19].any()
rng=np.random.default_rng(20261203);idx=rng.integers(0,20,(10000,20))
boot=C[:,idx,:].mean(2);lo,hi=np.quantile(boot,[.025,.975],axis=1)
def savecsv(name,header,rows):
 with open(O/name,'w') as f:w=csv.writer(f);w.writerow(header);w.writerows(rows)
savecsv('measurement_summary.csv',['n','id','measurement','category','mean_recovered','sd_recovered','variance_recovered','min','max','mean_ci_low','mean_ci_high','all_six_frequency','populations'],[[n,j+1,r['measurement'],r['category'],mean[s,j],sd[s,j],var[s,j],C[s,:,j].min(),C[s,:,j].max(),lo[s,j],hi[s,j],np.mean(C[s,:,j]==6),20] for s,n in enumerate(sizes) for j,r in enumerate(defs)])
savecsv('population_counts.csv',['n','population','id','measurement','loci_recovered'],[[n,i+1,j+1,r['measurement'],C[s,i,j]] for s,n in enumerate(sizes) for i in range(20) for j,r in enumerate(defs)])
savecsv('per_locus_detection.csv',['n','id','measurement','locus','detected_populations','frequency'],[[n,j+1,r['measurement'],l,int(D[s,:,j,k].sum()),freq[s,j,k]] for s,n in enumerate(sizes) for j,r in enumerate(defs) for k,l in enumerate(loci)])
fonts={}
for k,name in [('reg','SuisseIntl-Regular.otf'),('semi','SuisseIntl-SemiBold.otf'),('mono','SuisseIntlMono-Regular.otf')]:
 f='/Users/ryanyork/Library/Fonts/'+name;fontManager.addfont(f);fonts[k]=FontProperties(fname=f)
plt.rcParams.update({'font.family':fonts['reg'].get_name(),'font.size':11,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
cats=list(dict.fromkeys(r['category'] for r in defs));colors={c:next(r['color'] for r in defs if r['category']==c) for c in cats};x=np.arange(4)
def axis(ax):
 ax.set_xticks(x,[str(n) for n in sizes]);ax.grid(axis='y',color='#E4E9E7',lw=.65);ax.set_axisbelow(True)
 for t in ax.get_xticklabels()+ax.get_yticklabels():t.set_fontproperties(fonts['mono'])
def save(fig,name):
 for ext in ['png','svg','pdf']:fig.savefig(O/f'{name}.{ext}',dpi=190,facecolor='white')
 plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(15,7));fig.subplots_adjust(top=.78,bottom=.26,left=.07,right=.98,wspace=.18)
for j,r in enumerate(defs):
 for ax,y in zip(axs,[mean,sd]):ax.plot(x,y[:,j],color=r['color'],lw=1.3,alpha=.65,marker='o',ms=3)
for ax,t,yl in zip(axs,['A   Mean recovery','B   Between-population variability'],['Mean causal loci recovered (out of 6)','SD of causal loci recovered']):
 axis(ax);ax.set_title(t,loc='left',fontproperties=fonts['semi']);ax.set_ylabel(yl);ax.set_xlabel('Individuals per population')
axs[0].set_ylim(-.1,6.1);axs[1].set_ylim(-.03,max(sd.max()*1.12,1))
fig.suptitle('Population size changes both recovery and its consistency',x=.07,ha='left',fontsize=21,fontproperties=fonts['semi'])
fig.text(.07,.86,'50 measurements | 20 matched populations per size | Endpoint t = 120 | Ideal extensions',fontsize=12)
fig.legend(handles=[Line2D([0],[0],color=colors[c],lw=3,label=c) for c in cats],loc='lower center',bbox_to_anchor=(.52,.075),ncol=3,frameon=False,fontsize=10)
fig.text(.07,.035,'Each line is one measurement. SD describes variation among populations, not uncertainty in the mean.\nSizes are nested; calibration spans genome × 50 measurements × 25 ages. Constant controls are retained.',fontsize=10,color='#52665F')
save(fig,'recovery_mean_and_sd')
fig,axs=plt.subplots(10,5,figsize=(18,24));fig.subplots_adjust(left=.05,right=.98,top=.94,bottom=.05,hspace=.8,wspace=.25)
for j,(ax,r) in enumerate(zip(axs.flat,defs)):
 ax.errorbar(x,mean[:,j],yerr=sd[:,j],color=r['color'],lw=1.6,marker='o',ms=3,capsize=3);axis(ax);ax.set_ylim(-.15,6.5);ax.set_yticks([0,3,6]);ax.tick_params(labelsize=8)
 label=r['label'].replace(' (optical threshold; legacy ID)','').replace('joint ','').replace('dynamic ','')
 import textwrap
 ax.set_title(f'{j+1:02}  '+ '\n'.join(textwrap.wrap(label,30)),loc='left',fontsize=10,color=r['color'])
fig.suptitle('Recovery for each measurement: mean ± SD across 20 populations',fontsize=22,x=.05,ha='left',fontproperties=fonts['semi']);fig.text(.05,.96,'Endpoint t = 120; ideal extensions. All panels use identical axes. Error bars show SD, not confidence intervals.',fontsize=12)
fig.text(.05,.018,'Horizontal axis: individuals per population (100, 250, 500, 1,000). Vertical axis: causal loci recovered (0–6).\nShared genome × measurement × age permutation calibration; populations paired across nested sample sizes.',fontsize=12)
save(fig,'all50_mean_sd_small_multiples')
fig,axs=plt.subplots(1,2,figsize=(13,19),gridspec_kw={'wspace':.2});fig.subplots_adjust(left=.35,right=.97,top=.94,bottom=.08)
for ax,y,title,cmap,vmax in zip(axs,[mean,sd],['Mean recovery','Recovery SD'],['viridis','magma'],[6,float(sd.max())]):
 im=ax.imshow(y.T,aspect='auto',cmap=cmap,vmin=0,vmax=vmax);ax.set_xticks(x,sizes);ax.set_title(title,fontproperties=fonts['semi']);ax.set_xlabel('Individuals per population');fig.colorbar(im,ax=ax,orientation='horizontal',pad=.035,fraction=.018)
axs[0].set_yticks(range(50),[f"{j+1:02}  {r['label'].replace(' (optical threshold; legacy ID)','')}" for j,r in enumerate(defs)],fontsize=9);axs[1].set_yticks([])
for t,r in zip(axs[0].get_yticklabels(),defs):t.set_color(r['color'])
fig.suptitle('Measurement-specific recovery and variability',fontsize=21,fontproperties=fonts['semi']);save(fig,'all50_recovery_heatmaps')
summary=[]
for s,n in enumerate(sizes):
 summary.append(dict(n=n,grand_mean=float(mean[s].mean()),median_measurement_mean=float(np.median(mean[s])),median_sd=float(np.median(sd[s])),sd_iqr=np.quantile(sd[s],[.25,.75]).tolist(),sd_range=[float(sd[s].min()),float(sd[s].max())],zero_sd=int((sd[s]==0).sum()),zero_sd_nonzero_mean=int(((sd[s]==0)&(mean[s]>0)).sum())))
delta=sd[-1]-sd[0];gain=mean[-1]-mean[0]
# Resample population identities jointly across sizes and measurements for paired summaries.
bgain=(C[-1,idx].mean((1,2))-C[0,idx].mean((1,2)))
res=dict(by_size=summary,measurements_sd_increase=int((delta>1e-10).sum()),measurements_sd_decrease=int((delta<-1e-10).sum()),measurements_sd_unchanged=int((abs(delta)<=1e-10).sum()),mean_gain=float(gain.mean()),mean_gain_bootstrap_ci=np.quantile(bgain,[.025,.975]).tolist())
(O/'summary.json').write_text(json.dumps(res,indent=2));(O/'source_manifest.json').write_text(json.dumps(manifest,indent=2))
lines=['Endpoint recovery variability: ideal50; 20 C2 populations; n=100,250,500,1000.','All calculations use exact causal-marker adjusted p <= .05; 999 shared permutations over 1000 markers x 50 measurements x 25 ages. Constant controls count as zero recovery. No new mapping, simulation, or thresholds.','Sample SD uses denominator 19. Mean CIs are pointwise population bootstrap (10,000 draws); paired size comparisons resample the same population identities. Counts summarize six markers, not fine mapping. Low SD can reflect consistent failure.','The historical endpoint-only 63-observer correction is different; do not substitute these estimates for its reported recovery rates.','']
for q in summary:lines.append(str(q))
lines.append(str({k:v for k,v in res.items() if k!='by_size'}))
for j in [3,4,10,37,48]:lines.append(defs[j]['measurement']+': '+', '.join(f'n={n}: {mean[s,j]:.2f} ± {sd[s,j]:.2f}' for s,n in enumerate(sizes)))
(O/'RESULTS.txt').write_text('\n'.join(lines))
print('\n'.join(lines))
