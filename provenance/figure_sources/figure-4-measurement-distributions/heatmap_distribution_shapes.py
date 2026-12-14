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
plt.rcParams.update({'font.family':'Atkinson Hyperlegible Next','svg.fonttype':'none','pdf.fonttype':42})
O=Path(__file__).parent;bg='#FCF8F3'
summary=list(csv.DictReader(open(O/'distribution_summary.csv')));lookup={s['measurement']:s for s in summary}
cats=list(csv.DictReader(open('outputs/measurement-variance-50/category_assignments.csv')))
order=['Bulk biochemical assays','Optical imaging & spectroscopy','Quantitative fluorescence microscopy','Time-lapse microscopy','Reaction-sensitive biosensors','Perturbation-response assays']
titles=['Bulk molecular characterization','Optical imaging and spectroscopy','Quantitative fluorescence microscopy','Time-lapse microscopy','Activity-reporter imaging','Perturbation-response assays']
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
 rowcm=LinearSegmentedColormap.from_list('category',['#FFFFFF',c['color']])
 rgba[j]=rowcm(norm(np.nan_to_num(M[j],nan=0)))
 if not np.isfinite(M[j]).any():rgba[j]=to_rgba('#E6DFD7')
im=ax.imshow(rgba,aspect='auto',interpolation='nearest',extent=[0,1,49.5,-.5])
ax.set_yticks(range(50),[f"{int(c['order']):02d}  {lookup[c['measurement']]['label']}" for c in cs],fontsize=11)
ax.tick_params(axis='y',length=0,pad=23);ax.set_xticks([0,.25,.5,.75,1],['0','.25','.50','.75','1']);ax.set_xlabel('Measurement value scaled from its observed minimum (0) to maximum (1)',fontsize=13,labelpad=12)
for t in ax.get_xticklabels():t.set_fontfamily('Atkinson Hyperlegible Mono')
for s in ax.spines.values():s.set_visible(False)
examples={'mean_u':'①','mean_v':'①','u_cv':'②','dark_category':'③','spotted_category':'③','restricted_onset_delay':'④'}
# Bold labels identify the examples discussed in the accompanying text.
for tick,c in zip(ax.get_yticklabels(),cs):
 if c['measurement'] in examples:tick.set_fontweight('bold')

strip.imshow(np.array([to_rgba(c['color']) for c in cs])[:,None,:],aspect='auto');strip.axis('off')
start=0
for group in order:
 n=sum(c['category']==group for c in cs)
 if start:ax.axhline(start-.5,color=bg,lw=3);strip.axhline(start-.5,color=bg,lw=3)
 start+=n
for j in constant:ax.text(.5,j,'Constant: all values = 0 (scaling undefined)',ha='center',va='center',fontsize=11,color='#555555')
f.text(.045,.97,'Measurement types produce diverse distribution shapes',fontsize=24,weight='medium')
f.text(.045,.945,'Original F2 population · 1,000 individuals · 50 measurements',fontsize=15)
for j,(group,title) in enumerate(zip(order,titles)):
 c=next(c for c in cs if c['category']==group);x=.045+(j%3)*.32;y=.918-(j//3)*.021
 f.add_artist(plt.Rectangle((x,y-.002),.01,.009,transform=f.transFigure,facecolor=c['color'],edgecolor='none'));f.text(x+.017,y,title,fontsize=11)
# Six aligned gradient keys share the same absolute frequency normalization.
for gi,group in enumerate(order):
 c=next(c for c in cs if c['category']==group)
 cax=f.add_axes([.35,.078-gi*.0055,.59,.0045])
 grad=LinearSegmentedColormap.from_list('key',['white',c['color']])
 cax.imshow(np.linspace(0,1,256)[None,:],aspect='auto',cmap=grad,extent=[0,1,0,1])
 cax.set_yticks([])
 if gi==5:
  ticks=np.array([0,.01,.05,.1,.25,.5,1]);cax.set_xticks(np.sqrt(ticks),['0','1','5','10','25','50','100']);cax.tick_params(labelsize=10,length=3)
  cax.set_xlabel('Frequency relative to each measurement’s peak (%) · square-root color scaling',fontsize=12,labelpad=7)
 else:cax.set_xticks([])
 for sp in cax.spines.values():sp.set_visible(False)
f.text(.045,.009,'Each row uses 40 equal-width bins over its own range. Each row is scaled to its own peak frequency; colors do not compare absolute counts across measurements.',fontsize=12)
for ext in ['png','pdf','svg']:f.savefig(O/f'figure_4_distribution_shapes_category_gradients.{ext}',dpi=220,facecolor=bg)
apc.mpl._fix_svg_fonts_for_illustrator(str(O/'figure_4_distribution_shapes_category_gradients.svg'))
with open(O/'distribution_shapes_bin_frequencies.csv','w') as h:
 w=csv.writer(h);w.writerow(['measurement','raw_minimum','raw_maximum','scaled_bin_left','scaled_bin_right','fraction']);w.writerows(out)
(O/'distribution_shapes_caption.txt').write_text('Distribution heatmap for all 50 measurements in the original 1,000-individual F2 population. Rows are grouped by assay category, indicated by the colored strip. Each nonconstant measurement is scaled to its observed minimum and maximum and divided into 40 equal-width bins. White-to-category-color gradients indicate bin frequency divided by the peak bin frequency for that measurement, with square-root color scaling to expose lower-frequency bins. Each row therefore reaches its category color at its most frequent bin. Bold labels identify the example measurements discussed in the text. Absolute frequencies cannot be compared across rows. All observations are retained. The constant 1×1 contrast measurement is shown separately in gray. Scaling removes differences in location and range; similar marginal distributions do not imply correlation or shared genetic causes. Original noise and shuffle definitions are retained; the 13 extensions use ideal acquisition. Temporal and pulse measurements follow their defined windows.\n')
