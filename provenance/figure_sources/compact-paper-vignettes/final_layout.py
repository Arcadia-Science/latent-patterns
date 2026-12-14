from pathlib import Path
base=Path('outputs/compact-paper-vignettes/add_block_examples.py').read_text()
update=Path('outputs/compact-paper-vignettes/update_figures.py').read_text()
old="for ext in ['png','svg','pdf']:fig.savefig(ROOT/f'{name}.{ext}',dpi=240,facecolor=BGNEW)"
new="""layout_final(fig,name)
 for ext in ['png','svg','pdf']:fig.savefig(ROOT/f'{name}_aligned.{ext}',dpi=240,facecolor=BGNEW)"""
update=update.replace(old,new)
base=base.replace("s=Path('outputs/compact-paper-vignettes/update_figures.py').read_text()",'s='+repr(update))
def layout_final(fig,name):
 import numpy as np
 from matplotlib.colors import LinearSegmentedColormap
 # Remove headings, cohort labels and annotations above plots; keep panel letters.
 for t in list(fig.texts):
  if t.get_text() not in ['A','B','C','D']:t.remove()
 for a in fig.axes:a.set_title('')
 for t in list(fig.texts):
  if t.get_text() in ['A','B','C','D']:t.remove()
 for letter,x,y in [('A',.03,.97),('B',.52,.97),('C',.03,.51),('D',.52,.51)]:fig.text(x,y,letter,fontsize=38,color='#B9AFA7',va='top')
 if name=='Figure_7_updated':
  for a in list(fig.axes):
   if not a.axison:a.remove()
  aa=list(fig.axes)
  aa[0].set_position([.12,.62,.33,.32])
  aa[1].set_position([.59,.62,.15,.32]);aa[2].set_position([.80,.62,.15,.32])
  aa[3].set_position([.12,.16,.33,.31]);aa[4].set_position([.61,.16,.33,.31])
  aa[2].get_legend().remove()
  aa[2].legend(frameon=False,fontsize=14,loc='upper center',bbox_to_anchor=(.1,-.17),ncol=3,handletextpad=.15,columnspacing=.5,title=r'$D_v$ genotype',title_fontsize=14)
 else:
  # Keep the two data plots and the decomposition; rebuild the image examples.
  original=list(fig.axes)
  b,c,d=original[3],original[4],original[5]
  for a in original:
   if a not in [b,c,d]:a.remove()
  b.set_position([.62,.66,.32,.28])
  c.set_position([.13,.21,.32,.26]);d.set_position([.62,.21,.32,.26])
  # Shared eight acquisition examples, shown as a two-row gallery in panel A.
  widths=[1,2,4,5,8,10,20,40]
  z=np.load('outputs/turing-qtl/data/spatial_fields.npz');idx=list(z['individual_ids']).index('F2_0346');u0,v0=z['fields'][idx,-1].astype(float);mask=z['mask'];maximum=(u0*u0*v0)[mask].max()
  cm=LinearSegmentedColormap.from_list('moment_gray',['#FDF8F2','#484B50']);fields=[]
  for w in widths:
   u=u0.copy();v=v0.copy()
   for yy in range(0,40,w):
    for xx in range(0,40,w):
     sl=np.s_[yy:yy+w,xx:xx+w];m=mask[sl]
     if m.any():u[sl]=u[sl][m].mean();v[sl]=v[sl][m].mean()
   fields.append(np.where(mask,u*u*v,np.nan))
  for j,(w,field) in enumerate(zip(widths,fields)):
   x=.065+(j%4)*.105;y=.79-(j//4)*.17
   ia=fig.add_axes([x,y,.09,.09]);ia.imshow(field,cmap=cm,vmin=0,vmax=maximum,interpolation='nearest');ia.axis('off');ia.text(.5,-.13,str(w),transform=ia.transAxes,ha='center',fontsize=14.5,fontfamily='Atkinson Hyperlegible Mono')
  fig.text(.265,.565,'Block width (native pixels)',ha='center',fontsize=15,weight='medium')
  for a,ty,ly in [(b,.601,.568),(d,.151,.118)]:
   a.set_xlabel('')
   for j,field in enumerate(fields):
    xpos=.62+.32*((j+.3)/7.6)
    ia=fig.add_axes([xpos-.018,ty,.036,.036]);ia.imshow(field,cmap=cm,vmin=0,vmax=maximum,interpolation='nearest');ia.axis('off')
   fig.text(.78,ly,'Block width (native pixels)',ha='center',fontsize=15,weight='medium')
exec(compile(base,__file__,'exec'))
