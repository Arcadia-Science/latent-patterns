from pathlib import Path
import csv,json,html,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties,fontManager
from matplotlib.colors import BoundaryNorm
O=Path(sys.argv[1]) if len(sys.argv)>1 else Path('outputs/panel-size-development-50');rows=list(csv.DictReader((O/'minimum_panels.csv').open()));z=np.load(O/'recovery_arrays.npz');D=z['detected'];sizes=z['sizes'];ages=z['times']
defs=list(csv.DictReader(open('outputs/measurement-variance-50/category_assignments.csv')));names=[r['measurement'] for r in defs];labels=[r['label'] for r in defs]
short={38:'Mean U²V',49:'Pulse-induced field change (+1)',50:'Pulse-induced field change (+5)',1:'U production reference',2:'V production reference'}
label=lambda i:short.get(i,labels[i-1])
fonts={}
for k,f in [('reg','SuisseIntl-Regular.otf'),('semi','SuisseIntl-SemiBold.otf'),('mono','SuisseIntlMono-Regular.otf')]:
 prop=FontProperties(fname='/Users/ryanyork/Library/Fonts/'+f);fontManager.addfont(prop.get_file());prop.set_family(prop.get_name());fonts[k]=prop
plt.rcParams.update({'font.family':fonts['reg'].get_name(),'svg.fonttype':'none','axes.linewidth':.75})
sys.path.insert(0,str(Path.cwd()/'work/arcadia-slide-deps'));import arcadia_pycolor as ap
cmap=ap.gradients.viridis.to_mpl_cmap();cmap.set_bad('#ECEBE8')
lookup={(int(r['n']),r['window'],int(r['target_populations'])):r for r in rows}
maxval=max([int(r['minimum']) for r in rows if r['minimum']] or [1]);vmax=max(3,maxval)
fig,axs=plt.subplots(2,2,figsize=(19,10.5));fig.subplots_adjust(left=.075,right=.90,bottom=.17,top=.79,hspace=.55,wspace=.20)
for ax,target in zip(axs.flat,[16,18,19,20]):
 A=np.array([[float(lookup[int(n),str(t),target]['minimum'] or 'nan') for t in ages] for n in sizes])
 im=ax.imshow(A,aspect='auto',cmap=cmap,vmin=.5,vmax=vmax+.5,interpolation='nearest')
 ax.set_xticks(range(0,len(ages),2),ages[::2]);ax.set_yticks(range(4),sizes);ax.set_xlabel('Assay start age (model units)');ax.set_ylabel('Organisms per population')
 ax.set_title(f'All six loci in ≥{target}/20 populations ({target*5}%)',fontsize=14,pad=12)
 for i in range(4):
  for j in range(25):
   v=A[i,j];ax.text(j,i,'×' if np.isnan(v) else str(int(v)),ha='center',va='center',fontsize=10,fontproperties=fonts['mono'],color='#666666' if np.isnan(v) else ('black' if v>vmax*.65 else 'white'))
 for sp in ax.spines.values():sp.set_visible(False)
cax=fig.add_axes([.925,.23,.013,.50]);cb=fig.colorbar(im,cax=cax,ticks=range(1,vmax+1));cb.solids.set_rasterized(False);cb.set_label('Minimum number of measurement types',fontsize=12)
fig.text(.075,.945,'How many measurements are needed to recover all six loci?',fontsize=25,fontproperties=fonts['semi'])
fig.text(.075,.90,'Frozen ideal50 panel • Same 20 F2 populations at four nested sample sizes • One shared panel selected per age and size',fontsize=13)
fig.text(.075,.055,'× = even all 50 measurements fail the stated cohort-level target. Panels may differ between cells.\nEmpirical optima selected on these populations; percentages are observed frequencies, not prospective power guarantees.\nCommon genome × 50-measurement × 25-age calibration within each population and n; 999 permutations.',fontsize=11,linespacing=1.6)
for ext in ['png','svg']:fig.savefig(O/f'minimum_panel_size_by_age_and_n.{ext}',dpi=170)
plt.close(fig)
# Full panel ceiling: probability of all-six simultaneous recovery, not average locus recovery.
ceiling=D.any(axis=3).all(axis=3).sum(axis=1)
fig,ax=plt.subplots(figsize=(15,5.8));fig.subplots_adjust(left=.10,right=.90,bottom=.24,top=.78)
im=ax.imshow(ceiling,aspect='auto',vmin=0,vmax=20,cmap=cmap);ax.set_xticks(range(0,25,2),ages[::2]);ax.set_yticks(range(4),sizes);ax.set_xlabel('Assay start age (model units)');ax.set_ylabel('Organisms per population')
for i in range(4):
 for j in range(25):ax.text(j,i,str(ceiling[i,j]),ha='center',va='center',fontproperties=fonts['mono'],fontsize=10,color='black' if ceiling[i,j]>13 else 'white')
fig.colorbar(im,ax=ax,label='Populations recovering all six loci / 20',fraction=.025,pad=.025).solids.set_rasterized(False)
fig.text(.10,.92,'What can the complete 50-measurement panel recover?',fontsize=23,fontproperties=fonts['semi']);fig.text(.10,.07,'Union of calibrated marginal scans; same 20 populations across ages and nested sample sizes. No panel selection.',fontsize=11)
for ext in ['png','svg']:fig.savefig(O/f'full50_recovery_ceiling.{ext}',dpi=170)
plt.close(fig)
# Fixed interval curves: selected targets90% and100%, 5..120 and20..120.
fixed=[r for r in rows if r['type']=='fixed'];curve_rows=[]
fig,axs=plt.subplots(2,2,figsize=(16,10));fig.subplots_adjust(left=.08,right=.97,bottom=.14,top=.83,hspace=.55,wspace=.20)
styles={('fixed_5_120',18):('#3B9886','-'),('fixed_5_120',20):('#5088C5','-'),('fixed_20_120',18):('#F28360','--'),('fixed_20_120',20):('#7A77AB','--')}
for si,(n,ax) in enumerate(zip(sizes,axs.flat)):
 ax.plot(ages,ceiling[si]/20,color='#A8AAA5',lw=3,label='All 50 (ceiling)')
 for (win,target),(color,ls) in styles.items():
  r=lookup[int(n),win,target]
  if r['status']!='optimal':continue
  ids=[int(v) for v in r['selected_ids'].split(';')];sel=np.array(ids)-1
  success=D[si][:,:,sel,:].any(axis=2).all(axis=2);rate=success.mean(0)
  lab=f"{win.split('_')[1]}–120, ≥{target}/20: {len(ids)} measurements"
  ax.plot(ages,rate,color=color,ls=ls,lw=2,label=lab)
  for j,t in enumerate(ages):curve_rows.append(dict(n=int(n),window=win,target=target,time=int(t),recoveries=int(success[:,j].sum()),selected_ids=r['selected_ids']))
 ax.set(xlim=(0,120),ylim=(-.03,1.05),xlabel='Assay start age',ylabel='All-six recovery fraction',title=f'n = {n}');ax.legend(fontsize=9,frameon=False,loc='lower right');ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.15)
fig.text(.08,.94,'Can one fixed measurement panel work throughout development?',fontsize=23,fontproperties=fonts['semi']);fig.text(.08,.895,'Success criterion: all six loci at EVERY sampled age in the interval, in the same ≥18 or 20 populations.',fontsize=12)
fig.text(.08,.035,'Curves show age-specific recovery for retrospectively selected panels. Overlapping curves are possible.\nInfeasible interval/target combinations are omitted from curves and listed in the report.',fontsize=11)
for ext in ['png','svg']:fig.savefig(O/f'fixed_panel_recovery_curves.{ext}',dpi=170)
plt.close(fig)
if curve_rows:
 with (O/'fixed_panel_curves.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(curve_rows[0]));w.writeheader();w.writerows(curve_rows)
for r in rows:r['measurement_names']='; '.join(label(int(i)) for i in r['selected_ids'].split(';') if i)
with (O/'minimum_panels_annotated.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
lines=['50-MEASUREMENT PANEL SIZE ACROSS DEVELOPMENT','', '20 reused C2 validation populations; ideal50 observations; n100/250/500/1000 nested; 25 ages.','999 permutations per population-size over genome × 50 measurements × 25 ages.','Recovery = all six exact causal markers by union of marginal scans. Optima selected retrospectively.','', 'AGE-SPECIFIC MINIMA AT REPRESENTATIVE AGES (target20/20):']
for n in sizes:
 for t in [0,5,20,40,120]:
  r=lookup[int(n),str(t),20];lines.append(f"n={n} t={t}: minimum={r['minimum'] or 'infeasible'}; full50={r['full_panel_success']}/20; {r['selected_ids']}; {r['measurement_names']}")
lines+=['','FIXED-PANEL MINIMA:']
for r in fixed:
 r=lookup[int(r['n']),r['window'],int(r['target_populations'])];lines.append(f"n={r['n']} {r['window']} target={r['target_populations']}/20: minimum={r['minimum'] or 'infeasible'}, full50={r['full_panel_success']}/20; {r['measurement_names']}")
lines+=['','LIMITATIONS','One genetic architecture. Reused C2 cohort; not fresh prospective validation. n250 uses original sample; n100 subset, n500 superset.','Ideal50 retains legacy built-in noisy/coarse measurements; only thirteen additions use ideal acquisition.','The same nominal measurement at different ages can be a different biological observation. Forward assays run up to5 time units beyond assay start.','The minimum counts scalar readouts, not laboratory acquisitions, subjects, monetary cost or assay burden.','These minima apply to this common full-family threshold and marginal inference; they are not global across other methods or recalibrated subsets.','No claimed underlying95% power from19/20. All20 success has a two-sided Wilson95% lower bound approximately84%.','Full-interval infeasibility is an informative outcome, not evidence no later-age panel works.']
(O/'RESULTS.txt').write_text('\n'.join(lines)+'\n')
def table(rs):
 cols=['n','window','target_populations','full_panel_success','minimum','measurement_names']
 return '<table><tr>'+''.join('<th>'+html.escape(c)+'</th>' for c in cols)+'</tr>'+''.join('<tr>'+''.join('<td>'+html.escape(str(r[c] or '—'))+'</td>' for c in cols)+'</tr>' for r in rs)+'</table>'
(O/'report.html').write_text('''<!doctype html><meta charset="utf-8"><title>Panel size across development</title><style>body{font:16px system-ui;max-width:1400px;margin:40px auto;padding:20px;color:#263c36}img{width:100%}table{border-collapse:collapse;font-size:13px}td,th{border:1px solid #ddd;padding:8px;text-align:left}p{max-width:1000px;line-height:1.5}</style><h1>Minimum measurement panels across development and sample size</h1><p>All 50 frozen measurements; 20 independent populations of the original architecture, reused from the endpoint validation cohort. Sample sizes are nested. Each minimum is a retrospectively optimized shared panel, not a prospective power estimate.</p><img src="minimum_panel_size_by_age_and_n.png"><img src="full50_recovery_ceiling.png"><h2>Fixed panels</h2><img src="fixed_panel_recovery_curves.png">'''+table([r for r in rows if r['type']=='fixed'])+'''<h2>Interpretation and limitations</h2><p>The union of marginal scans is calibrated using 999 row permutations over the full genome × 50 measurements × 25 ages within each population and sample size. Subsets retain that threshold. Each counted population must recover all six loci; fixed panels must do so at every sampled age in the interval. Infeasibility means the complete panel fails the requested empirical target.</p><p>Panel choice uses these same outcomes. The results characterize this cohort and architecture, and do not validate a selected panel on new populations. One scalar readout is not necessarily one experimental acquisition. Ideal acquisition applies to the thirteen extensions; legacy noisy/coarse measurements and controls remain included.</p><p><a href="minimum_panels_annotated.csv">All empirical optima</a> · <a href="RESULTS.txt">Results</a> · <a href="PROTOCOL.txt">Protocol</a> · <a href="recovery_arrays.npz">Recovery arrays</a></p>''')
print('\n'.join(lines[:30]))
