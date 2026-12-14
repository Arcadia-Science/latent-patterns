import os
os.environ['MPLCONFIGDIR']='/tmp/patternqtl-mpl'
from pathlib import Path
import csv,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties,fontManager
O=Path(__file__).resolve().parent;root=O.parent.parent;source=root/'outputs/panel-size-development-50'
z=np.load(source/'recovery_arrays.npz');D=z['detected'].astype(bool);sizes=z['sizes'];times=z['times'];loci=z['loci'].astype(str).tolist()
defs=list(csv.DictReader(open(root/'outputs/measurement-variance-50/category_assignments.csv')));names=[r['measurement'] for r in defs]
with np.load(source/'populations/mapping_01_n250.npz') as a:available=a['available']
for n in sizes:
 for p in range(1,21):
  with np.load(source/'populations'/f'mapping_{p:02}_n{n}.npz') as a:assert np.array_equal(a['available'],available)
F=D.mean(1);C=D.sum(-1);M=C.mean(1);M[:,~available]=np.nan

def writecsv(name,header,rows):
 with open(O/name,'w') as f:w=csv.writer(f);w.writerow(header);w.writerows(rows)
writecsv('age_measurement_locus_recovery.csv',['n','age','id','measurement','locus','available','detected_populations','total_populations','frequency'],[[n,t,j+1,names[j],l,bool(available[a,j]),int(D[s,:,a,j,k].sum()) if available[a,j] else '',20,F[s,a,j,k] if available[a,j] else ''] for s,n in enumerate(sizes) for a,t in enumerate(times) for j in range(50) for k,l in enumerate(loci)])
rows=[]
for s,n in enumerate(sizes):
 for j,name in enumerate(names):
  for k,l in enumerate(loci):
   if not(available[1,j] and available[-1,j]):continue
   early=D[s,:,1,j,k];late=D[s,:,-1,j,k]
   rows.append([n,j+1,name,l,int(early.sum()),int(late.sum()),int((early&late).sum()),int((early&~late).sum()),int((~early&late).sum()),int((~early&~late).sum())])
writecsv('paired_changes_t5_t120.csv',['n','id','measurement','locus','early_detected','late_detected','both','lost','gained','neither'],rows)
# Fixed menu for summaries: 48 types available from age 5 onward, including constant control.
menu=available[1:].all(0);assert menu.sum()==48
writecsv('mean_recovery_fixed_menu.csv',['n','age','measurements','mean_loci','sd_population_mean'],[[n,t,int(menu.sum()),float(C[s,:,a,menu,:].mean()) if False else float(C[s,:,a][:,menu].mean()),float(C[s,:,a][:,menu].mean(1).std(ddof=1))] for s,n in enumerate(sizes) for a,t in enumerate(times) if a>=1])
# Descriptive frequency switches, not independent tests.
stats=[]
for s,n in enumerate(sizes):
 early=F[s,1,menu];late=F[s,-1,menu]
 stats.append(dict(n=int(n),menu_measurements=int(menu.sum()),high_to_low_pairs=int(((early>=.8)&(late<=.2)).sum()),low_to_high_pairs=int(((early<=.2)&(late>=.8)).sum())))
(O/'switch_summary.json').write_text(json.dumps(stats,indent=2))
font={}
for k,n in [('reg','SuisseIntl-Regular.otf'),('semi','SuisseIntl-SemiBold.otf'),('mono','SuisseIntlMono-Regular.otf')]:
 path='/Users/ryanyork/Library/Fonts/'+n;fontManager.addfont(path);font[k]=FontProperties(fname=path)
plt.rcParams.update({'font.family':font['reg'].get_name(),'font.size':11,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
def save(fig,name):
 for ext in ['png','svg','pdf']:fig.savefig(O/f'{name}.{ext}',dpi=160,facecolor='white')
 plt.close(fig)
for s in [1,3]:
 fig,axs=plt.subplots(1,6,figsize=(21,19),sharey=True);fig.subplots_adjust(left=.24,right=.98,top=.92,bottom=.10,wspace=.14)
 cmap=plt.get_cmap('viridis').copy();cmap.set_bad('#EEEEEE')
 for k,ax in enumerate(axs):
  mat=F[s,:,:,k].T.copy();mat[~available.T]=np.nan
  im=ax.imshow(mat,aspect='auto',origin='upper',cmap=cmap,vmin=0,vmax=1,extent=[-2.5,122.5,49.5,-.5]);ax.set_xticks([0,40,80,120]);ax.set_title(loci[k],fontproperties=font['semi']);ax.set_xlabel('Age');ax.tick_params(axis='y',length=0)
 axs[0].set_yticks(range(50),[f"{j+1:02} {r['label'].replace(' (optical threshold; legacy ID)','')}" for j,r in enumerate(defs)],fontsize=9)
 for t,r in zip(axs[0].get_yticklabels(),defs):t.set_color(r['color'])
 cb=fig.colorbar(im,ax=list(axs),orientation='horizontal',fraction=.018,pad=.045);cb.set_label('Fraction of 20 populations detecting the causal locus')
 fig.suptitle(f'Development changes which loci a measurement reveals (n = {sizes[s]:,})',fontsize=23,fontproperties=font['semi']);fig.text(.24,.95,'Same populations and correction across ages; ideal extensions. Grey: measurement not yet available.',fontsize=12)
 fig.text(.24,.025,'Age is assay start for forward measurements; these can extend up to five additional model time units.\nFixed-age measurements retain their specified age. Calibration: genome × 50 measurements × 25 ages.',fontsize=11)
 save(fig,f'all50_developmental_recovery_n{sizes[s]}')
# Six informative measurement trajectories, one line for each locus, two population-size figures.
chosen=['mean_v','u_cv','optical_cv_40','single_point_blue','joint_U2V','mean_u'];lc=['#5088C5','#F28360','#3B9886','#7A77AB','#CC9900','#C5557B']
for s in [1,3]:
 fig,axs=plt.subplots(2,3,figsize=(16,9));fig.subplots_adjust(top=.84,bottom=.17,left=.07,right=.98,wspace=.22,hspace=.35)
 for ax,name in zip(axs.flat,chosen):
  j=names.index(name)
  for k,l in enumerate(loci):ax.plot(times,F[s,:,j,k],label=l,color=lc[k],lw=1.8,ls=['-','--',':','-.','-','--'][k],marker='o',ms=2)
  ax.set_title(defs[j]['label'].replace('joint U2V','Mean U²V'),loc='left',fontproperties=font['semi']);ax.set_ylim(-.03,1.03);ax.set_xticks([0,20,40,80,120]);ax.set_yticks([0,.5,1]);ax.grid(axis='y',color='#E4E9E7');ax.set_xlabel('Developmental time (model units)')
  if name in [chosen[0],chosen[3]]:ax.set_ylabel('Detection frequency')
 handles,labels=axs.flat[0].get_legend_handles_labels();fig.legend(handles,labels,ncol=6,loc='lower center',bbox_to_anchor=(.5,.065),frameon=False)
 fig.suptitle(f'Timing changes locus visibility within the same assay (n = {sizes[s]:,})',fontsize=22,x=.07,ha='left',fontproperties=font['semi']);fig.text(.07,.90,'20 matched populations; all curves use the same age-wide calibration. Overlapping lines are expected.',fontsize=12)
 fig.text(.07,.025,'Examples selected retrospectively to illustrate gains, losses, and stability; not an optimized measurement panel.\nInitial states are near each individual’s parameter-dependent equilibrium, so genetic associations can precede pattern formation.',fontsize=10)
 save(fig,f'selected_measurement_trajectories_n{sizes[s]}')
# Paired-population bootstrap intervals for mean V a and diffusion contrasts.
rng=np.random.default_rng(20261203);idx=rng.integers(0,20,(10000,20));contrast=[]
for s in [1,3]:
 for name in chosen:
  j=names.index(name)
  for k,l in enumerate(loci):
   delta=D[s,:,-1,j,k].astype(float)-D[s,:,1,j,k];ci=np.quantile(delta[idx].mean(1),[.025,.975]);contrast.append([int(sizes[s]),name,l,float(delta.mean()),*ci])
writecsv('selected_paired_frequency_changes.csv',['n','measurement','locus','t120_minus_t5','bootstrap_ci_low','bootstrap_ci_high'],contrast)
print('Switches:',stats)
for s in [1,3]:
 print('n=',sizes[s])
 for name in chosen:
  j=names.index(name);print(name, 't5',D[s,:,1,j].sum(0).tolist(),'t20',D[s,:,4,j].sum(0).tolist(),'t120',D[s,:,-1,j].sum(0).tolist())
