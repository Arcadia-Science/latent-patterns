from pathlib import Path
s=Path('outputs/section3-complementarity-figure/render_four_larger_points.py').read_text()
exec(s.rsplit("for ext in ['png','svg','pdf']:",1)[0])
O=Path('outputs/compact-paper-vignettes')
a=axes[0]
for line in list(a.lines)[1:]:line.remove()
a.get_legend().remove()
rs=[r for r in read('outputs/panel-recovery-validation/family_curves.csv') if r['family']=='independent']
a.fill_between([f(r,'size') for r in rs],[100*f(r,'min_architecture') for r in rs],[100*f(r,'max_architecture') for r in rs],color=blue,alpha=.15,edgecolor='none',zorder=0)
fig.text(.12,.925,'Independent-effect architectures',fontsize=17,weight='semibold')
fig.text(.12,.90,'3 architectures · 2 populations each',fontsize=15)
a.set_position([.12,.59,.33,.28])
fig.text(.12,.455,'10 fresh populations · n = 250',fontsize=15)
fig.text(.61,.455,'20 matched population sets · n = 250',fontsize=15)
for ax in axes[1:3]:
 for collection in ax.collections:
  if hasattr(collection,'get_facecolors'):
   old=collection.get_facecolors()
   if len(old):
    import matplotlib.colors as mc
    col=mc.to_hex(old[0]);mapping={blue:'#F3C7E2',orange:'#DA9085',purple:'#964222'}
    if col.lower() in {k.lower() for k in mapping}:collection.set_color(next(v for k,v in mapping.items() if k.lower()==col.lower()));collection.set_alpha(.85)
# Refresh the genotype legend after recoloring.
axes[2].get_legend().remove();axes[2].legend(frameon=False,fontsize=15,loc='upper center',bbox_to_anchor=(.40,-.19),ncol=3,handletextpad=.2,columnspacing=.6)
for ext in ['png','svg','pdf']:fig.savefig(O/f'Complementarity_vignette_Artboard1.{ext}',dpi=240,facecolor=BG)
