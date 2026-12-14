import os
os.environ['MPLCONFIGDIR']='/tmp/patternqtl-mpl'
from pathlib import Path
import numpy as np,csv,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.colors import LinearSegmentedColormap
import arcadia_pycolor as apc
apc.mpl.setup(font_dirpath="/Users/ryanyork/Library/Fonts")
O=Path(__file__).resolve().parent;root=O.parent.parent
for f in Path('/Users/ryanyork/Library/Fonts').glob('Atkinson*.ttf'):fm.fontManager.addfont(str(f))
fonts={k:fm.FontProperties(fname='/Users/ryanyork/Library/Fonts/'+v) for k,v in {'reg':'AtkinsonHyperlegibleNext-Regular.ttf','medium':'AtkinsonHyperlegibleNext-Medium.ttf','semi':'AtkinsonHyperlegibleNext-SemiBold.ttf','mono':'AtkinsonHyperlegibleMono-Regular.ttf','italic':'AtkinsonHyperlegibleNext-LightItalic.ttf'}.items()}
plt.rcParams.update({'font.family':fonts['reg'].get_name(),'font.size':15,'text.color':'#09090A','axes.labelcolor':'#09090A','axes.edgecolor':'#09090A','axes.linewidth':.75,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42})
z=np.load(root/'outputs/turing-qtl/data/spatial_fields.npz');mask=z['mask'];U=z['fields'][:,-1,0].astype(float);ids=z['individual_ids'];v=U[:,mask];cv=v.std(1)/v.mean(1);order=np.argsort(cv,kind='stable');rel=U/v.mean(1)[:,None,None]
# Same tissue ranks as the earlier six-example figure.
ix=np.argsort(cv)[np.rint(np.linspace(0,999,6)).astype(int)]
cm=LinearSegmentedColormap.from_list('custom_tissue_relative', ['#EDE0D6', '#F898AE', '#3B9886'], N=1024)
# A: high-resolution raster of all native sites; C: editable cell polygons.
canvas=np.ones((25*44,40*44,4))
for rank,i in enumerate(order):
 tile=cm(np.clip(rel[i]/2,0,1));tile[~mask]=1
 y=(rank//40)*44+2;x=(rank%40)*44+2;canvas[y:y+40,x:x+40]=tile
fig=plt.figure(figsize=(16,15),facecolor='white')
def panel(letter,title,x,y):
 fig.text(x,y,letter,fontproperties=fonts['reg'],fontsize=35,color='#B9AFA7',va='center')
 fig.text(x+.04,y,title,fontproperties=fonts['medium'],fontsize=17,va='center')
panel('A','Endpoint tissue patterns',.025,.966)
fig.text(.975,.962,'n = 1,000    t = 120',ha='right',fontproperties=fonts['mono'],fontsize=14.5)
a=fig.add_axes([.04,.395,.935,.55]);a.imshow(canvas,interpolation='nearest');a.axis('off')
fig.text(.05,.383,'Tissues ordered by increasing spatial U contrast, left to right and then top to bottom',fontproperties=fonts['italic'],fontsize=15,color='#484B50')
panel('B','Distribution of spatial contrast',.025,.337)
panel('C','Examples across the contrast distribution',.405,.337)
b=fig.add_axes([.075,.107,.285,.193]);hist,bins,_=b.hist(cv,bins=np.linspace(0,1.2,37),color=apc.colors.aegean.hex_code,edgecolor='none',linewidth=0)
b.margins(y=0);b.set_ylim(0,140);apc.mpl.style_plot(b,monospaced_axes='both');b.set_xlim(0,1.2);b.set_xticks([0,.3,.6,.9,1.2]);b.set_xlabel('Within-tissue U contrast (CV)',fontproperties=fonts['medium'],fontsize=15);b.set_ylabel('Number of tissues',fontproperties=fonts['medium'],fontsize=15);b.tick_params(length=5,width=.75)
b.axvline(np.median(cv),color='#484B50',lw=1,ls='--');b.text(.98,.96,'Median 0.58\nIQR 0.36–0.74',transform=b.transAxes,ha='right',va='top',fontproperties=fonts['mono'],fontsize=14.5)
for t in b.get_xticklabels()+b.get_yticklabels():t.set_fontproperties(fonts['mono']);t.set_fontsize(14.5)
for j,i in enumerate(ix):
 row=j//3;col=j%3;x=.465+col*.175;y=.218-row*.125
 ax=fig.add_axes([x,y,.105,.09]);mesh=ax.pcolormesh(np.where(mask,rel[i],np.nan),cmap=cm,vmin=0,vmax=2,shading='flat',linewidth=.15,edgecolors='face',antialiased=False);ax.set_aspect('equal');ax.invert_yaxis();ax.axis('off')
 ax.text(.5,-.04,f'CV {cv[i]:.2f}',transform=ax.transAxes,ha='center',va='top',fontproperties=fonts['mono'],fontsize=14.5)
cbax=fig.add_axes([.515,.056,.32,.012]);cb=fig.colorbar(mesh,cax=cbax,orientation='horizontal',extend='max');cb.outline.set_visible(False);cb.set_ticks([0,1,2],labels=['0','1','2']);cb.ax.tick_params(length=3,width=.75)
for t in cb.ax.get_xticklabels():t.set_fontproperties(fonts['mono']);t.set_fontsize(14.5)
cb.set_label('U / tissue mean U (panels A and C)',fontproperties=fonts['medium'],fontsize=15,labelpad=7)
for ext in ['png','svg','pdf']:fig.savefig(O/f'figure_2_tissue_diversity.{ext}',dpi=300,facecolor='white')
apc.mpl._fix_svg_fonts_for_illustrator(str(O/'figure_2_tissue_diversity.svg'))
plt.close(fig)
with open(O/'tissue_order.csv','w') as f:
 w=csv.writer(f);w.writerow(['rank','row','column','sample','cv','example_panel']);
 for rank,i in enumerate(order):w.writerow([rank+1,rank//40+1,rank%40+1,ids[i],cv[i],list(ix).index(i)+1 if i in ix else ''])
stats=dict(n=len(cv),active_sites=int(mask.sum()),time=120,minimum=float(cv.min()),maximum=float(cv.max()),median=float(np.median(cv)),q25=float(np.quantile(cv,.25)),q75=float(np.quantile(cv,.75)),fraction_sites_color_clipped=float((rel[:,mask]>2).mean()),example_ids=[str(ids[i]) for i in ix],example_cv=cv[ix].tolist())
(O/'statistics.json').write_text(json.dumps(stats,indent=2))
(O/'caption.txt').write_text('Figure 2. A simple genotype-to-parameter architecture generates diverse spatial patterns. (A) Endpoint U concentration fields for all 1,000 individuals in the benchmark F2 population, ordered by increasing within-tissue coefficient of variation (CV), left to right and then top to bottom. Each disk represents one simulated tissue with 1,020 active sites on a 40 × 40 grid, at t = 120 model time units. (B) Distribution of spatial U contrast, calculated as the population standard deviation of U across active sites divided by its spatial mean. The dashed line marks the median. Values span approximately zero to 1.16 (median 0.58; interquartile range 0.36–0.74). (C) Six tissues selected at approximately the 0th, 20th, 40th, 60th, 80th, and 100th percentiles of CV, read left to right and then top to bottom. Panels A and C share a color scale for U divided by each tissue’s mean U; differences in mean abundance are therefore normalized away. Colors saturate above twice the tissue mean. The examples span spatial contrast and are not a comprehensive classification of pattern morphology. Histogram bin width: 1/30 CV units.\n')
(O/'README.txt').write_text('Updated using the installed Arcadia PyColor implementation (mpl.setup, style_plot, custom Shell–Rose–Seaweed tissue gradient retained at user request, Aegean histogram). Current font defaults: Atkinson Hyperlegible Next and Atkinson Hyperlegible Mono, superseding Suisse in the 2024 PDF. 15pt body/axis labels,14.5pt numbers,17pt headings,.75pt black axes,no grid,no histogram baseline gap. 35pt neutral panel letters retained from panel-layout guide. SVG font properties normalized for Illustrator with package helper. Tissue scale0–2 relative to individual mean, unchanged statistics, order, and examples. Full-population panel is raster; histogram, examples, axes and text are vector. References: https://github.com/Arcadia-Science/arcadia-pycolor ; https://github.com/Arcadia-Science/arcadiathemeR ; https://thestacks.org/publications/result-chlorella-tractability .\n')
assert len(set(order))==1000 and mask.sum()==1020 and int(hist.sum())==1000
print(O)
