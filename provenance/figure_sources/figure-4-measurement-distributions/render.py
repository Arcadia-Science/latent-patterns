import os
os.environ['MPLCONFIGDIR']='/tmp/patternqtl-mpl'
from pathlib import Path
source=Path('outputs/measurement-distributions-50/plot.py')
# Reuse audited input checks, definitions, and binning, without running old exports.
ns={'__file__':str(source.resolve())};exec(source.read_text().split('fig=figure(defs,10,5')[0],ns)
globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
import arcadia_pycolor as apc
apc.mpl.setup(font_dirpath='/Users/ryanyork/Library/Fonts')
O=Path('outputs/figure-4-measurement-distributions');bg='#FCF8F3'
reg=FontProperties(fname=str(fp/'AtkinsonHyperlegibleNext-Regular.ttf'));semi=FontProperties(fname=str(fp/'AtkinsonHyperlegibleNext-SemiBold.ttf'));mono=FontProperties(fname=str(fp/'AtkinsonHyperlegibleMono-Regular.ttf'));italic=FontProperties(fname=str(fp/'AtkinsonHyperlegibleNext-Italic.ttf'))
plt.rcParams.update({'font.family':reg.get_name(),'svg.fonttype':'none','pdf.fonttype':42})
cats=list(csv.DictReader(open('outputs/measurement-variance-50/category_assignments.csv')))
catorder=['Bulk biochemical assays','Optical imaging & spectroscopy','Quantitative fluorescence microscopy','Time-lapse microscopy','Reaction-sensitive biosensors','Perturbation-response assays'];lookup={c['measurement']:c for c in cats}
titles=['Bulk molecular characterization','Optical imaging and spectroscopy','Quantitative fluorescence microscopy','Time-lapse microscopy','Activity-reporter imaging','Perturbation-response assays']
fig=plt.figure(figsize=(22,34),facecolor=bg)
fig.text(.055,.984,'Different measurements reveal different distributions of phenotypic variation',fontsize=24,fontproperties=semi,va='top')
fig.text(.055,.966,'Benchmark F2 population · 1,000 individuals · 50 measurements',fontsize=16,fontproperties=reg,va='top')
# Consistent row dimensions; category headers occupy their own band.
y=.944
for ci,cat in enumerate(catorder):
 ds=[d for d in defs if lookup[d['name']]['category']==cat];color=lookup[ds[0]['name']]['color'];nr=int(np.ceil(len(ds)/5))
 fig.text(.018,y,chr(65+ci),fontsize=30,color='#B9AFA7',fontproperties=reg,va='top')
 fig.text(.055,y-.002,f'{titles[ci]} ({len(ds)})',fontsize=19,fontproperties=semi,va='top',color='#202723')
 y-=.027
 for j,d in enumerate(ds):
  row,col=divmod(j,5);ax=fig.add_axes([.06+col*.188,y-row*.056-.032,.146,.032],facecolor=bg)
  key=d['name'];mode,bins,counts,width=stats[key]
  if mode=='histogram':ax.bar(bins[:-1],counts,width=np.diff(bins),align='edge',color=color,linewidth=0)
  else:
   ax.bar(bins,counts,width=width,color=color,linewidth=0)
   if len(bins)==1:
    ax.set_xlim(bins[0]-.65,bins[0]+.65);ax.set_xticks([bins[0]]);ax.text(.97,.88,'Constant',ha='right',transform=ax.transAxes,fontproperties=italic,fontsize=11)
   elif len(bins)==2:ax.set_xticks(bins)
  if mode=='histogram':ax.xaxis.set_major_locator(MaxNLocator(3))
  ax.yaxis.set_major_locator(MaxNLocator(3,integer=True));ax.set_ylim(0,max(counts)*1.12)
  form=ScalarFormatter(useOffset=False);form.set_powerlimits((-3,4));ax.xaxis.set_major_formatter(form)
  for sp in ['top','right']:ax.spines[sp].set_visible(False)
  ax.tick_params(length=3,width=.75,pad=3)
  for tick in ax.get_xticklabels()+ax.get_yticklabels():tick.set_fontproperties(mono);tick.set_fontsize(10)
  ax.xaxis.get_offset_text().set_fontproperties(mono);ax.xaxis.get_offset_text().set_fontsize(9)
  label=labels.get(key,d['label']);label='\n'.join(textwrap.wrap(f"{int(d['order']):02d}  {label}",32))
  ax.set_title(label,fontproperties=semi,fontsize=12,loc='left',pad=6)
  if key=='restricted_onset_delay':ax.text(.96,.9,'Limit = 120',ha='right',transform=ax.transAxes,fontproperties=italic,fontsize=9)
 y-=nr*.056+.006
fig.text(.012,.49,'Number of individuals',rotation=90,fontsize=16,fontproperties=reg,va='center')
fig.text(.51,.031,'Measurement value (native scale; axes vary among panels)',ha='center',fontsize=16,fontproperties=reg)
fig.text(.055,.015,'Temporal and pulse assays follow their specified windows. Original noise and shuffle controls retained; extensions use ideal acquisition.',fontsize=12,fontproperties=reg)
for ext in ['png','pdf','svg']:fig.savefig(O/f'figure_4_distributions.{ext}',dpi=200,facecolor=bg)
apc.mpl._fix_svg_fonts_for_illustrator(str(O/'figure_4_distributions.svg'))
with open(O/'distribution_summary.csv','w') as f:w=csv.DictWriter(f,fieldnames=summary[0]);w.writeheader();w.writerows(summary)
(O/'caption.txt').write_text('Figure 4. Measurement choice produces diverse phenotypic distributions within the same population. Distributions of 50 measurements across the 1,000 individuals in the benchmark F2 population, grouped into six assay-inspired categories (A–F). Numbers identify measurements in the measurement table. Endpoint measurements use t = 120; temporal and perturbation-response measurements follow their specified windows. The original 37 measurements retain their defined acquisition conditions and controls; the 13 extensions use ideal acquisition. Histograms show counts in 15–45 equal-width bins, chosen using a bounded Freedman–Diaconis rule; measurements with at most 30 distinct values use count bars. All observations are retained, with no transformations or smoothing. Axis scales vary among measurements. The 1×1 image-contrast measurement is constant; onset-delay values at the observation limit include censored observations. Colors indicate assay category.\n')
print('Saved; bottom of panels',y)
