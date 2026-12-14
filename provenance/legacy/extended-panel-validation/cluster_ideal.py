from pathlib import Path
import csv,sys,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties,fontManager
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
O=Path('outputs/extended-panel-validation');root=Path.cwd()
rows=list(csv.DictReader(open('outputs/measurement-variance-50/category_assignments.csv')))
names=[r['measurement'] for r in rows]; loci=['a','b','Du','Dv','k','mu']
data={(r['measurement'],r['locus']):r for r in csv.DictReader((O/'measurement_recovery_summary.csv').open()) if r['n']=='250'}
keys=[name if i<37 else 'ideal_'+name for i,name in enumerate(names)]
A=np.array([[float(data[k,l]['rate']) for l in loci] for k in keys]); n=50
assert A.shape==(50,6) and np.isfinite(A).all()
D=np.sqrt(((A[:,None,:]-A[None,:,:])**2).sum(axis=2))
members={i:[i] for i in range(n)};children={};height={i:0 for i in range(n)};active=list(range(n));merges=[]
while len(active)>1:
 d,a,b=min((float(D[np.ix_(members[a],members[b])].mean()),a,b) for ai,a in enumerate(active) for b in active[ai+1:]);k=n+len(merges)
 if min(members[a])>min(members[b]):a,b=b,a
 children[k]=(a,b);members[k]=members[a]+members[b];height[k]=d;merges.append([a,b,d]);active=[x for x in active if x not in [a,b]]+[k]
def leaves(k):return [k] if k<n else leaves(children[k][0])+leaves(children[k][1])
order=leaves(active[0]);cats=list(dict.fromkeys(r['category'] for r in rows));colors={r['category']:r['color'] for r in rows}
sys.path.insert(0,str(root/'work/arcadia-slide-deps'));import arcadia_pycolor as ap
cmap=ap.gradients.viridis.to_mpl_cmap()
fonts={}
for k,f in [('reg','SuisseIntl-Regular.otf'),('semi','SuisseIntl-SemiBold.otf'),('mono','SuisseIntlMono-Regular.otf')]:
 prop=FontProperties(fname='/Users/ryanyork/Library/Fonts/'+f);fontManager.addfont(prop.get_file());prop.set_family(prop.get_name());fonts[k]=prop
plt.rcParams.update({'font.family':fonts['reg'].get_name(),'svg.fonttype':'none','axes.linewidth':.75})
fig=plt.figure(figsize=(15,19));den=fig.add_axes([.045,.13,.105,.70]);strip=fig.add_axes([.16,.13,.012,.70]);ax=fig.add_axes([.185,.13,.34,.70]);cax=fig.add_axes([.185,.075,.34,.012])
ypos={k:float(i) for i,k in enumerate(order)}
def draw(k):
 if k<n:return ypos[k]
 a,b=children[k];ya,yb=draw(a),draw(b);h=height[k];den.plot([height[a],h,h,height[b]],[ya,ya,yb,yb],color='black',lw=.8);ypos[k]=(ya+yb)/2;return ypos[k]
draw(active[0]);den.set(xlim=(height[active[0]]*1.05,0),ylim=(n-.5,-.5),yticks=[],xlabel='Linkage distance')
for sp in ['top','left','right']:den.spines[sp].set_visible(False)
strip.imshow(np.array([cats.index(rows[i]['category']) for i in order])[:,None],aspect='auto',cmap=ListedColormap([colors[c] for c in cats]),vmin=0,vmax=len(cats)-1);strip.axis('off')
im=ax.imshow(A[order],aspect='auto',cmap=cmap,vmin=0,vmax=1,interpolation='nearest')
ax.set_xticks(range(6),['a','b',r'$D_U$',r'$D_V$','k',r'$\mu$'],fontsize=16);ax.xaxis.tick_top();ax.tick_params(length=0)
short={'expression_u':'U production reference','expression_v':'V production reference','spotted_category':'Patterned / unpatterned (optical)','joint_U2V':'Mean U²V','joint_covUV':'Spatial covariance: U, V','joint_covU2V':'Spatial covariance: U², V','dynamic_U_slope':'Short-term mean U slope','dynamic_V_slope':'Short-term mean V slope','dynamic_field_change1':'Field change over next 1 unit','activity_mean':'Mean reaction activity','activity_cv':'Spatial activity contrast','activity_lag_change1':'Lagged reporter change','pulse_V_depletion05':'Pulse-induced V depletion rate','pulse_U_response1':'Pulse-induced mean U response','pulse_field_response1':'Pulse-induced field change, +1','pulse_field_response5':'Pulse-induced field change, +5'}
labels=[f'{i+1:02d}  '+short.get(names[i],rows[i]['label']) for i in order]
ax.set_yticks(range(n),labels,fontsize=11.5);ax.yaxis.tick_right();ax.tick_params(axis='y',pad=10)
for sp in ax.spines.values():sp.set_visible(False)
for r,i in enumerate(order):
 for j in range(6):ax.text(j,r,str(round(A[i,j]*20)),ha='center',va='center',fontproperties=fonts['mono'],fontsize=10,color='black' if A[i,j]>.60 else 'white')
cb=fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[0,.25,.5,.75,1]);cb.solids.set_rasterized(False);cb.set_label('Causal-locus recovery fraction',fontsize=13)
fig.text(.045,.97,'Which measurements recover the same genetic effects?',fontsize=23,fontproperties=fonts['semi'])
fig.text(.045,.944,'Ideal 50-measurement panel • 20 independent F2 populations • n = 250 per population',fontsize=14)
fig.text(.045,.921,'Cells show populations recovering each causal marker out of 20; numbers before labels retain original measurement IDs.',fontsize=12)
fig.legend(handles=[Patch(color=colors[c],label=c) for c in cats],loc='upper left',bbox_to_anchor=(.04,.907),ncol=2,frameon=False,fontsize=12)
fig.text(.045,.023,'Rows: average-linkage clustering of Euclidean distances between six-locus recovery profiles; no row scaling.\nCommon calibration: 999 permutations over genome × 63 outputs (37 legacy + 13 ideal + 13 limited).\nSimilar recovery profiles do not establish redundant measurements. Columns retain causal-parameter order.',fontsize=11,color='#484B50')
for ext in ['png','svg']:fig.savefig(O/('all50_ideal_recovery_n250_clustered.'+ext),dpi=180)
with (O/'ideal_recovery_cluster_order.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['heatmap_row','measurement_id','measurement','category']+loci)
 for j,i in enumerate(order):w.writerow([j+1,i+1,names[i],rows[i]['category']]+list(A[i]))
np.savez_compressed(O/'ideal_recovery_clustering.npz',order=order,distances=D,merges=merges)
