from pathlib import Path
p=Path('outputs/figure-7-developmental-recovery/render_solid_lines.py')
ns={'__file__':str(p.resolve())};exec(p.read_text().split("for ext in ['png','pdf','svg']")[0],ns)
globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle,FancyArrowPatch
from matplotlib.lines import Line2D
for t in list(f.texts):t.remove()
f.set_size_inches(1000/72,1100/72)
for col,n in enumerate([250,1000]):f.text(.49+col*.33,.955,f'n = {n:,}',ha='center',fontproperties=mono)
shortnames=['Mean V\nconcentration','Single-point\nblue reflectance','Mean U²V','Mean reaction\nactivity (kU²V)']
z=np.load('outputs/turing-qtl/data/spatial_fields.npz');idx=list(z['individual_ids']).index('F2_0346');mask=z['mask'];U,V=z['fields'][idx,-1].astype(float)
r=next(r for r in csv.DictReader(open('outputs/extended-measurement-pilot/extended50_ideal.csv')) if r['individual_id']=='F2_0346');uv=U**2*V;k=float(r['activity_mean'])/float(r['joint_U2V'])
fields=[V,np.exp(-.9*U-.05*V),uv,k*uv];fills=['#F898AE','#5088C5','#3B9886','#3B9886']
plots=list(f.axes)
for i in range(4):
 top=.90-i*.20
 f.text(.015,top,chr(65+i),fontsize=38,color='#B9AFA7',va='top')
 f.text(.075,top-.005,shortnames[i],fontproperties=semi,va='top',linespacing=1.15)
 for col in range(2):
  ax=plots[2*i+col];ax.set_position([.355+col*.33,top-.15,.285,.14]);ax.set_ylabel('');ax.set_xlabel('');ax.set_xticks([0,40,80,120]);ax.set_xticklabels(['0','40','80','120'],fontproperties=mono)
  if col==1:ax.set_yticklabels([])
  if i==3:ax.set_xlabel('')
 # Icons on left, with the operation described once rather than a redundant output bar.
 x=.085;y=top-.134;w=.065;h=w/1.1
 icon=f.add_axes([x,y,w,h]);field=fields[i];cm=LinearSegmentedColormap.from_list('field',[bg,fills[i]])
 icon.pcolormesh(np.where(mask,field/field[mask].mean(),np.nan),cmap=cm,vmin=0,vmax=2,edgecolors='face',linewidth=.1);icon.set_aspect('equal');icon.set_xlim(0,40);icon.set_ylim(40,0);icon.axis('off')
 if i==1:icon.add_patch(Circle((20.5,20.5),2.8,fill=False,ec='black',lw=1))
 f.add_artist(FancyArrowPatch((.155,y+h*.5),(.185,y+h*.5),transform=f.transFigure,arrowstyle='-|>',mutation_scale=10,lw=1,color='#484B50'))
 f.text(.195,y+h*.5,'One site' if i==1 else 'Mean',fontproperties=reg,va='center')
 if i<3:f.add_artist(Line2D([.075,.97],[top-.183,top-.183],transform=f.transFigure,color='#DED7CF',lw=.65))
f.text(.305,.515,'Populations detecting the locus (out of 20)',rotation=90,ha='center',va='center',fontproperties=medium)
f.text(.65,.105,'Developmental time (model units)',ha='center',fontproperties=medium)
for ext in ['png','pdf','svg']:f.savefig(O/f'Fig7_Developmental-recovery_clean-layout.{ext}',dpi=200,facecolor=bg)
apc.mpl._fix_svg_fonts_for_illustrator(str(O/'Fig7_Developmental-recovery_clean-layout.svg'))
