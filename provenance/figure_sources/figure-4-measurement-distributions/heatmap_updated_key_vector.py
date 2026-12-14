import os
os.environ['MPLCONFIGDIR']='/tmp/patternqtl-mpl'
from pathlib import Path
import csv,textwrap
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm,to_rgba,LinearSegmentedColormap
import arcadia_pycolor as apc
apc.mpl.setup(font_dirpath='/Users/ryanyork/Library/Fonts')
plt.rcParams.update({'font.family':'Atkinson Hyperlegible Next','svg.fonttype':'none','pdf.fonttype':42,'pdf.compression':9})
O=Path(__file__).parent;bg='#FCF8F3'
summary=list(csv.DictReader(open(O/'distribution_summary.csv')));lookup={s['measurement']:s for s in summary}
cats=list(csv.DictReader(open('outputs/measurement-variance-50/category_assignments.csv')))
order=['Bulk biochemical assays','Optical imaging & spectroscopy','Quantitative fluorescence microscopy','Time-lapse microscopy','Reaction-sensitive biosensors','Perturbation-response assays']
titles=['Bulk molecular characterization','Optical imaging and spectroscopy','Quantitative fluorescence microscopy','Time-lapse microscopy','Activity-reporter imaging','Perturbation-response assays']
palette=dict(zip(order,['#5088C5','#F28360','#B5BEA4','#BABEE0','#F7B846','#A96789']))
for c in cats:c['color']=palette[c['category']]
cs=[c for group in order for c in cats if c['category']==group]
rows=list(csv.DictReader(open('outputs/extended-measurement-pilot/extended50_ideal.csv')));assert len(rows)==1000
edges=np.linspace(0,1,41);M=[];constant=[];out=[]
for j,c in enumerate(cs):
 x=np.array([float(r[c['measurement']]) for r in rows]);lo,hi=x.min(),x.max()
 if hi==lo: p=np.full(40,np.nan);constant.append(j)
 else:p=np.histogram((x-lo)/(hi-lo),edges)[0]/len(x);assert np.isclose(p.sum(),1)
 M.append(p)
 for k,v in enumerate(p):out.append([c['measurement'],lo,hi,edges[k],edges[k+1],v])
M=np.array(M)
peaks=np.array([np.nanmax(row) if np.isfinite(row).any() else np.nan for row in M]); M=M/peaks[:,None]
f=plt.figure(figsize=(17,19),facecolor=bg);ax=f.add_axes([.35,.13,.59,.76]);strip=f.add_axes([.335,.13,.008,.76])
cm=apc.gradients.viridis.to_mpl_cmap();cm.set_bad('#E6DFD7')
norm=PowerNorm(.5,0,1)
rgba=np.empty((50,40,4))
for j,c in enumerate(cs):
 rowcm=LinearSegmentedColormap.from_list('category',[bg,c['color']])
 rgba[j]=rowcm(norm(np.nan_to_num(M[j],nan=0)))
 if not np.isfinite(M[j]).any():rgba[j]=to_rgba('#E6DFD7')
for j in range(50):
 for k in range(40):ax.add_patch(plt.Rectangle((k/40,j-.5),1/40,1,facecolor=rgba[j,k],edgecolor='none'))
ax.set(xlim=(0,1),ylim=(49.5,-.5))
ax.set_yticks(range(50),[f"{int(c['order']):02d}  {lookup[c['measurement']]['label']}" for c in cs],fontsize=15)
ax.tick_params(axis='y',length=0,pad=23);ax.set_xticks([0,.25,.5,.75,1],['0','.25','.50','.75','1']);ax.set_xlabel('Measurement value scaled from its observed minimum (0) to maximum (1)',fontsize=15,labelpad=12)
for t in ax.get_xticklabels():t.set_fontfamily('Atkinson Hyperlegible Mono')
for s in ax.spines.values():s.set_visible(False)
examples={'mean_u':'①','mean_v':'①','u_cv':'②','dark_category':'③','spotted_category':'③','restricted_onset_delay':'④'}
# Bold labels identify the examples discussed in the accompanying text.
for tick,c in zip(ax.get_yticklabels(),cs):
 if c['measurement'] in examples:tick.set_fontweight('bold')

for j,c in enumerate(cs):strip.add_patch(plt.Rectangle((0,j-.5),1,1,facecolor=c['color'],edgecolor='none'))
strip.set(xlim=(0,1),ylim=(49.5,-.5));strip.axis('off')
start=0
for group in order:
 n=sum(c['category']==group for c in cs)
 if start:ax.axhline(start-.5,color=bg,lw=3);strip.axhline(start-.5,color=bg,lw=3)
 start+=n
for j in constant:ax.text(.5,j,'Constant: all values = 0 (scaling undefined)',ha='center',va='center',fontsize=15,color='#555555')
f.text(.045,.97,'Measurement types produce diverse distribution shapes',fontsize=24,weight='medium')
f.text(.045,.945,'Original F2 population · 1,000 individuals · 50 measurements',fontsize=15)
for j,(group,title) in enumerate(zip(order,titles)):
 c=next(c for c in cs if c['category']==group);x=.045+(j%3)*.32;y=.918-(j//3)*.021
 f.add_artist(plt.Rectangle((x,y-.002),.01,.009,transform=f.transFigure,facecolor=c['color'],edgecolor='none'));f.text(x+.017,y,title,fontsize=15)
# Six aligned gradient keys share the same absolute frequency normalization.
for gi,group in enumerate(order):
 c=next(c for c in cs if c['category']==group)
 cax=f.add_axes([.35,.078-gi*.0055,.59,.0045])
 grad=LinearSegmentedColormap.from_list('key',[bg,c['color']])
 for kk in range(256):cax.add_patch(plt.Rectangle((kk/256,0),1/256,1,facecolor=grad(kk/255),edgecolor='none'))
 cax.set(xlim=(0,1),ylim=(0,1))
 cax.set_yticks([])
 if gi==5:
  ticks=np.array([0,.01,.05,.1,.25,.5,1]);cax.set_xticks(np.sqrt(ticks),['0','1','5','10','25','50','100']);cax.tick_params(labelsize=14.5,length=3)
  cax.set_xlabel('Frequency relative to each measurement’s peak (%) · square-root color scaling',fontsize=15,labelpad=7)
 else:cax.set_xticks([])
 for sp in cax.spines.values():sp.set_visible(False)
for ext in ['png','pdf','svg']:f.savefig(O/f'figure_4_distribution_shapes_updated_key_vector.{ext}',dpi=220,facecolor=bg)
