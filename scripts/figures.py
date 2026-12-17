"""Portable scientific plots for paper Figures 1,3–8; approved artwork is separate.
Optional ARCADIA_FONT_DIR supplies locally licensed/installed fonts.
"""
from pathlib import Path
import os,csv,json
import argparse
parser = argparse.ArgumentParser(description=__doc__)
group = parser.add_mutually_exclusive_group()
group.add_argument('--from-seed', dest='from_seed', action='store_true')
group.add_argument('--archive', dest='from_seed', action='store_false',
                   help='Use historical archived inputs')
parser.set_defaults(from_seed=True)
args = parser.parse_args()
R=Path(__file__).resolve().parents[1];B=R/'build/from_seed/paper' if args.from_seed else R/'build';O=B/'figures';O.mkdir(parents=True,exist_ok=True)
BENCH=R/'build/from_seed/benchmark' if args.from_seed else R/'data/raw/benchmark'
os.environ.setdefault('MPLCONFIGDIR',str(B/'mpl'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap,LogNorm,PowerNorm
fonts=Path(os.environ.get('ARCADIA_FONT_DIR',str(Path.home()/'Library/Fonts')))
if fonts.is_dir():
 for f in fonts.glob('Atkinson*.ttf'):font_manager.fontManager.addfont(str(f))
installed={f.name for f in font_manager.fontManager.ttflist};family='Atkinson Hyperlegible Next' if 'Atkinson Hyperlegible Next' in installed else 'DejaVu Sans'
plt.rcParams.update({'font.family':family,'font.size':12,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.75,'svg.fonttype':'none','pdf.fonttype':42,'figure.facecolor':'#FDF8F2','axes.facecolor':'#FDF8F2'})
BG='#FDF8F2';C={'a':'#FBC7E3','b':'#E68B81','Du':'#A13B15','Dv':'#049CC9','k':'#B1C8D4','mu':'#537075'};LOCI=list(C)
def read(p):
 with open(p) as f:return list(csv.DictReader(f))
def save(fig,name):
 for ext in ('png','svg','pdf'):fig.savefig(O/f'{name}.{ext}',dpi=180,bbox_inches='tight')
 plt.close(fig)
def letters(axs):
 for a,l in zip(np.ravel(axs),'ABCDEFGH'):a.text(-.16,1.06,l,transform=a.transAxes,fontsize=28,color='#B9AFA7')
D=read(R/'definitions/categories.csv');names=[r['measurement'] for r in D];catnames=list(dict.fromkeys(r['category'] for r in D));cols=['#5088C5','#F28360','#B5BEA4','#BABEE0','#F7B846','#A96789'];catcolors=dict(zip(catnames,cols));ordered=[i for c in catnames for i,r in enumerate(D) if r['category']==c]
y=read(BENCH/'extended50_ideal.csv');Y=np.array([[float(r[k]) for k in names] for r in y]);labels={r['measurement']:r['label'] for r in read(R/'definitions/display_labels.csv')}
# Figure1: observed diversity; conceptual reaction cartoon remains author artwork.
f,axs=plt.subplots(1,2,figsize=(12,5),layout='constrained');cv=Y[:,4];axs[0].hist(cv,bins=np.linspace(0,1.2,37),color='#8F8885');axs[0].axvline(np.median(cv),color='#484B50',ls='--');axs[0].set(xlabel='Within-tissue U contrast (SD / mean)',ylabel='Individuals')
z=np.load(BENCH/'spatial_fields.npz');U=z['fields'][:,-1,0];mask=z['mask'];order=np.argsort(cv,kind='stable');canvas=np.full((25*44,40*44),np.nan)
for j,i in enumerate(order):
 tile=U[i]/U[i][mask].mean();canvas[(j//40)*44:(j//40)*44+40,(j%40)*44:(j%40)*44+40]=np.where(mask,tile,np.nan)
cm=LinearSegmentedColormap.from_list('tissue',['#EDE0D6','#F898AE','#3B9886']);axs[1].imshow(canvas,cmap=cm,vmin=0,vmax=2);axs[1].axis('off');letters(axs);save(f,'figure1_data')
# Figure3: row-peak normalized histograms, background-to-category colors.
f,a=plt.subplots(figsize=(12,15));H=np.zeros((50,40))
for row,j in enumerate(ordered):
 v=Y[:,j];span=np.ptp(v)
 if span==0:a.axhspan(row-.5,row+.5,color='#DDD7D1');continue
 h=np.histogram((v-v.min())/span,bins=np.linspace(0,1,41))[0];H[row]=h/h.max()
 a.imshow(H[row:row+1],extent=(0,1,row+.5,row-.5),aspect='auto',cmap=LinearSegmentedColormap.from_list('category',[BG,catcolors[D[j]['category']]]),norm=PowerNorm(.5,vmin=0,vmax=1))
a.set(ylim=(49.5,-.5),yticks=range(50),yticklabels=[f'{j+1:02} {labels[names[j]]}' for j in ordered],xlabel='Measurement value scaled to its observed range');a.tick_params(axis='y',labelsize=9);f.text(.5,.01,'Color: bin frequency relative to each row peak; square-root scaling. Constant row is gray.',ha='center',fontsize=9);f.subplots_adjust(left=.30,bottom=.07);save(f,'figure3_distributions')
# Figure4: calibrated benchmark mapping.
r=read(B/'benchmark_mapping.csv');M=np.array([[float(next(x for x in r if x['measurement']==names[j] and x['locus']==l)['lod']) for l in LOCI] for j in ordered]);P=np.array([[float(next(x for x in r if x['measurement']==names[j] and x['locus']==l)['adjusted_p']) for l in LOCI] for j in ordered]);f,(a,b)=plt.subplots(1,2,figsize=(12,15),gridspec_kw={'width_ratios':[5,1]},sharey=True,layout='constrained');im=a.imshow(M,aspect='auto',norm=LogNorm(.02,700),cmap='viridis');yy,xx=np.where(P<=.05);a.scatter(xx,yy,fc='white',ec='#484B50',s=15,lw=.5);a.set(xticks=range(6),xticklabels=LOCI,yticks=range(50),yticklabels=[f'{j+1:02} {labels[names[j]]}' for j in ordered],xlabel='Locus affecting parameter');a.tick_params(axis='y',labelsize=9);b.barh(range(50),(P<=.05).sum(1),color=[catcolors[D[j]['category']] for j in ordered]);b.set(xlim=(0,6),xticks=[0,3,6],xlabel='Loci detected');f.colorbar(im,ax=[a,b],label='LOD',fraction=.025);save(f,'figure4_mapping')
# Figure5: LOD strength and population-size dependence.
f,axs=plt.subplots(1,3,figsize=(16,5),layout='constrained');rng=np.random.default_rng(7)
for k,l in enumerate(LOCI):
 v=M[:,k];v=v[np.isfinite(v)];axs[0].scatter(k+rng.uniform(-.18,.18,len(v)),v,s=15,color='#8F8885');q=np.quantile(v,[.25,.5,.75]);axs[0].plot([k,k],q[[0,2]],color='black');axs[0].plot([k-.1,k+.1],[q[1]]*2,color='black')
axs[0].set(yscale='log',xticks=range(6),xticklabels=LOCI,ylabel='LOD');axs[0].axhline(json.loads((B/'paper_numbers.json').read_text())['benchmark']['threshold'],color='black',ls='--')
r=read(B/'measurement_recovery.csv');sizes=[100,250,500,1000]
for name in names:
 rr=[next(x for x in r if x['measurement']==name and int(x['n'])==n) for n in sizes];axs[1].plot(sizes,[float(x['mean_recovered']) for x in rr],color='#D1D9DD',lw=.7)
for name,col in [('mean_v','#F898AE'),('u_cv','#3B9886'),('joint_U2V','#B5BEA4')]:
 rr=[next(x for x in r if x['measurement']==name and int(x['n'])==n) for n in sizes];axs[1].errorbar(sizes,[float(x['mean_recovered']) for x in rr],yerr=[float(x['sd_recovered']) for x in rr],label=labels[name],color=col,marker='o')
axs[1].set(xlabel='Individuals per population',ylabel='Causal loci recovered');axs[1].legend(frameon=False,fontsize=9)
r=read(B/'replicate_endpoint_lod.csv')
for name,col in [('joint_U2V','#B5BEA4'),('mean_green','#F28360')]:
 vals=np.array([[float(x['lod']) for x in r if x['measurement']==name and x['locus']=='k' and int(x['n'])==n] for n in sizes]);q=np.quantile(vals,[.25,.5,.75],axis=1);axs[2].plot(sizes,q[1],color=col,label=labels[name],marker='o');axs[2].fill_between(sizes,q[0],q[2],color=col,alpha=.2)
axs[2].set(yscale='log',xlabel='Individuals per population',ylabel='LOD at k');axs[2].legend(frameon=False,fontsize=9);letters(axs);save(f,'figure5_replicates')
# Figure6: ages are real numeric ages; missing readouts remain missing.
r=read(B/'developmental_recovery.csv');f,axs=plt.subplots(4,2,figsize=(12,13),sharex=True,sharey=True,layout='constrained')
for row,name in enumerate(['mean_v','single_point_blue','joint_U2V','activity_mean']):
 for col,n in enumerate([250,1000]):
  a=axs[row,col]
  for l in LOCI:
   rr=[x for x in r if x['measurement']==name and x['locus']==l and int(x['n'])==n];a.plot([int(x['age']) for x in rr],[float(x['detected_populations']) if x['detected_populations'] else np.nan for x in rr],color=C[l],label=l)
  a.set_title(f'{labels[name]} · n={n}');a.set(ylim=(-.5,20.5),yticks=[0,10,20]);a.set_xlabel('Developmental time (model units)')
  if col==0:a.set_ylabel('Populations detecting locus / 20')
axs[0,0].legend(ncol=3,frameon=False,fontsize=9);save(f,'figure6_development')
# Figure7: independent-family curves and the fixed adjustment vignette.
f,axs=plt.subplots(2,2,figsize=(12,10),layout='constrained');r=read(B/'panel_curves.csv');a=axs[0,0];x=[int(v['size']) for v in r];a.plot(x,[100*float(v['recovery']) for v in r],color='#5088C5');a.fill_between(x,[100*float(v['min_architecture']) for v in r],[100*float(v['max_architecture']) for v in r],color='#5088C5',alpha=.15);a.set(xlabel='Number of measurements',ylabel='Causal loci recovered (%)')
axs[0,1].remove();sub=f.add_subplot(222);sub.axis('off');bb=[sub.inset_axes([.05,.12,.36,.84]),sub.inset_axes([.61,.12,.36,.84])];r=[x for x in read(B/'dv_pilot_points.csv' if args.from_seed else R/'evidence/dv-complementarity-mechanism/saved_points.csv') if x['architecture']=='independent_1' and x['replicate']=='0']
for a,key,col in zip(bb,['green','residual'],['#F28360','#C99E90']):a.scatter([float(x['U']) for x in r],[float(x[key]) for x in r],s=10,color=col,alpha=.8);a.set(xlabel='Mean U',ylabel='Green reflectance' if key=='green' else 'Adjusted reflectance')
r=read(B/'dv_fresh.csv');ts=['U','green','joint','residual'];a=axs[1,0];a.bar(range(4),[sum(int(x['detected']) for x in r if x['test']==t) for t in ts],color=['#8F8885','#8F8885','#5088C5','#7A77AB']);a.set(xticks=range(4),xticklabels=['Mean U','Green','Joint pair','Adjustment'],ylabel='Populations detecting Dv / 10',ylim=(0,10))
r=read(B/'dv_background_summary.csv');a=axs[1,1]
for test,col in [('green','#8F8885'),('joint','#5088C5'),('residual','#7A77AB')]:
 rr=[x for x in r if x['test']==test];a.plot([float(x['scale']) for x in rr],[int(x['detected_populations']) for x in rr],color=col,label=test,marker='o')
a.set(xlabel='b and μ genetic-effect multiplier',ylabel='Populations detecting Dv / 20',ylim=(0,20),yticks=[0,5,10,15,20],xticks=[0,.5,1,2]);a.legend(frameon=False);letters([axs[0,0],sub,axs[1,0],axs[1,1]]);save(f,'figure7_complementarity')
# Figure8: same illustrative tissue, same acquisition widths, distinct inference targets.
f,axs=plt.subplots(2,2,figsize=(12,10),layout='constrained');a=axs[0,0];a.axis('off');widths=[1,2,4,5,8,10,20,40];idx=list(z['individual_ids']).index('F2_0346');u0,v0=z['fields'][idx,-1].astype(float);maximum=(u0*u0*v0)[mask].max();cm=LinearSegmentedColormap.from_list('moment',[BG,'#484B50'])
for j,w in enumerate(widths):
 u=u0.copy();v=v0.copy()
 for yy in range(0,40,w):
  for xx in range(0,40,w):
   sl=np.s_[yy:yy+w,xx:xx+w];m=mask[sl]
   if m.any():u[sl]=u[sl][m].mean();v[sl]=v[sl][m].mean()
 ia=a.inset_axes([.02+(j%4)*.25,.55-(j//4)*.45,.22,.30]);ia.imshow(np.where(mask,u*u*v,np.nan),cmap=cm,vmin=0,vmax=maximum);ia.axis('off');ia.text(.5,-.07,str(w),transform=ia.transAxes,ha='center')
r=read(B/'coarse_recovery.csv');a=axs[0,1]
for l in ['b','Du','Dv','k']:a.plot(range(8),[int(next(x for x in r if int(x['width'])==w and x['locus']==l)['detected_populations']) for w in widths],color=C[l],label=l,marker='o')
a.set(xticks=range(8),xticklabels=widths,xlabel='Block width (native pixels)',ylabel='Populations detecting locus / 20');a.legend(ncol=4,frameon=False)
r=read(B/'coarse_coefficients.csv');a=axs[1,0]
for j,(key,sign,col) in enumerate([('native',1,'#B9AFA7'),('variance',-1,'#C3C3C3'),('covariance',-1,'#777777'),('coarse',1,'#484B50')]):
 vals=[sign*float(x[key]) for x in r];xx=np.arange(2)+(j-1.5)*.18;a.bar(xx,vals,.16,color=col,label=key if sign==1 else '− '+key)
 if j==0:
  a.scatter(xx,vals,s=70,facecolors=BG,edgecolors=col,zorder=5)
  for x,yv in zip(xx,vals):a.annotate('≈0',(x,yv),xytext=(0,10),textcoords='offset points',ha='center')
a.axhline(0,color='#484B50',lw=.7);a.set(xticks=[0,1],xticklabels=['Du','Dv'],ylabel='Additive effect on measurement');a.legend(ncol=2,frameon=False,fontsize=9)
r=read(B/'parameter_prediction.csv');a=axs[1,1]
for l in ['b','Du','Dv','k']:a.plot(range(8),[float(next(x for x in r if int(x['width'])==w and x['parameter']==l)['r2']) for w in widths],color=C[l],marker='o')
a.set(xticks=range(8),xticklabels=widths,xlabel='Block width (native pixels)',ylabel='Held-out parameter prediction R²',ylim=(0,1));letters(axs);save(f,'figure8_coarse')
(O/'render_info.json').write_text(json.dumps(dict(font=family,note='Data-figure reconstruction; manual Illustrator layouts and cartoon not regenerated.'),indent=2));print('Rendered seven data figures; Figure 2 is a conceptual illustration.')
