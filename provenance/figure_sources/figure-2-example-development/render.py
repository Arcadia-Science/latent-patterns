import os
os.environ['MPLCONFIGDIR']='/tmp/patternqtl-mpl'
from pathlib import Path
import numpy as np,json,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.colors import LinearSegmentedColormap
import arcadia_pycolor as apc
apc.mpl.setup(font_dirpath='/Users/ryanyork/Library/Fonts')
O=Path(__file__).resolve().parent;R=O.parent.parent
spec=json.loads((R/'outputs/figure-2-tissue-diversity-arcadia/statistics.json').read_text());z=np.load(R/'outputs/turing-qtl/data/spatial_fields.npz');mask=z['mask'];ids=z['individual_ids'].astype(str);ix=[list(ids).index(s) for s in spec['example_ids']]
F=np.load(R/'outputs/molecular-state-space/fields.npy',mmap_mode='r');times=[0,10,20,40,80,120];ti=np.array(times)//5
end=F[ix,-1,0];assert np.allclose(end,z['fields'][ix,-1,0][:,mask],rtol=1e-5,atol=2e-5)
reg=fm.FontProperties(fname='/Users/ryanyork/Library/Fonts/AtkinsonHyperlegibleNext-Regular.ttf');mono=fm.FontProperties(fname='/Users/ryanyork/Library/Fonts/AtkinsonHyperlegibleMono-Regular.ttf');med=fm.FontProperties(fname='/Users/ryanyork/Library/Fonts/AtkinsonHyperlegibleNext-Medium.ttf')
plt.rcParams.update({'svg.fonttype':'none','pdf.fonttype':42})
cm=LinearSegmentedColormap.from_list('custom_tissue',['#EDE0D6','#F898AE','#3B9886'],N=1024)
fig=plt.figure(figsize=(15,14),facecolor='white');fig.text(.04,.965,'Development of the six example tissues',fontproperties=med,fontsize=21);fig.text(.04,.935,'Rows follow the order in Figure 2C, from low to high endpoint contrast.',fontsize=15)
left=.23;right=.95;bottom=.16;top=.89;w=(right-left)/6;h=(top-bottom)/6
records=[]
for row,i in enumerate(ix):
 y=top-(row+1)*h
 fig.text(.04,y+h*.60,ids[i],fontproperties=mono,fontsize=14.5,va='center');fig.text(.04,y+h*.35,f'Final CV {spec["example_cv"][row]:.2f}',fontproperties=mono,fontsize=14.5,color='#484B50',va='center')
 for col,(t,j) in enumerate(zip(times,ti)):
  u=F[i,j,0].astype(float);rel=u/u.mean();im=np.full(mask.shape,np.nan);im[mask]=rel
  ax=fig.add_axes([left+col*w+.008,y+.01,w-.016,h-.02]);mesh=ax.pcolormesh(im,cmap=cm,vmin=0,vmax=2,edgecolors='face',linewidth=.15,antialiased=False);ax.set_aspect('equal');ax.invert_yaxis();ax.axis('off')
  records.append([row+1,ids[i],t,float(u.mean()),float(u.std()/u.mean())])
axis=fig.add_axes([left,.15,right-left,.001]);axis.set_xlim(-.5,5.5);axis.set_xticks(range(6),[str(t) for t in times]);axis.set_yticks([]);axis.spines[['left','right','top']].set_visible(False);axis.tick_params(axis='x',length=5,pad=7);axis.set_xlabel('Developmental time (model units)',fontproperties=med,fontsize=15,labelpad=12)
for t in axis.get_xticklabels():t.set_fontproperties(mono);t.set_fontsize(14.5)
ca=fig.add_axes([.40,.065,.35,.012]);cb=fig.colorbar(mesh,cax=ca,orientation='horizontal',extend='max');cb.outline.set_visible(False);cb.set_ticks([0,1,2]);cb.set_label('U / tissue mean U',fontproperties=med,fontsize=15,labelpad=5)
for t in ca.get_xticklabels():t.set_fontproperties(mono);t.set_fontsize(14.5)
fig.text(.04,.015,'Snapshot columns are equally spaced; time intervals are not. Shared color scale across tissues and ages.',fontsize=12,color='#484B50')
for ext in ['png','svg','pdf']:fig.savefig(O/f'six_tissues_development.{ext}',dpi=250,facecolor='white')
apc.mpl._fix_svg_fonts_for_illustrator(str(O/'six_tissues_development.svg'))
with open(O/'sample_times.csv','w') as f:wr=csv.writer(f);wr.writerow(['row','individual_id','time','mean_u','cv_u']);wr.writerows(records)
(O/'caption.txt').write_text('Development of the six tissues shown in Figure 2C. Rows retain the original example order, selected to span endpoint U contrast. Columns show saved U fields at t = 0, 10, 20, 40, 80, and 120 model time units. Columns are equally spaced for display and do not represent equal time intervals. Color shows U divided by the spatial mean U of that tissue at that age, using the same 0–2 scale throughout; values above 2 saturate. Thus, changes in mean abundance are normalized away. Final CV values refer to t = 120. Each tissue contains 1,020 active grid sites; fields are the original benchmark population trajectories, with endpoint agreement checked against Figure 2 data.\n')
print('Endpoint agreement verified for all six examples.')
