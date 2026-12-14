from pathlib import Path
p=Path('outputs/figure-7-developmental-recovery/render_solid_lines.py')
ns={'__file__':str(p.resolve())};exec(p.read_text().split("for ext in ['png','pdf','svg']")[0],ns)
globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle,FancyArrowPatch
z=np.load('outputs/turing-qtl/data/spatial_fields.npz');idx=list(z['individual_ids']).index('F2_0346');mask=z['mask'];U,V=z['fields'][idx,-1].astype(float)
r=next(r for r in csv.DictReader(open('outputs/extended-measurement-pilot/extended50_ideal.csv')) if r['individual_id']=='F2_0346')
uv=U**2*V;k=float(r['activity_mean'])/float(r['joint_U2V']);fields=[V,np.exp(-.9*U-.05*V),uv,k*uv]
keys=['mean_v','single_point_blue','joint_U2V','activity_mean'];fieldlabels=['V','Blue','U²V','kU²V'];fills=['#F898AE','#5088C5','#3B9886','#3B9886']
for i,(field,key,label,color) in enumerate(zip(fields,keys,fieldlabels,fills)):
 top=.89-i*.205
 # Group the miniature beneath the measurement name; leave room above the plots.
 x=.17;y=top-.012;w=.038;h=.038/1.1
 icon=f.add_axes([x,y,w,h]);vals=field[mask];normfield=field/vals.mean()
 cm=LinearSegmentedColormap.from_list('field',[bg,color])
 icon.pcolormesh(np.where(mask,normfield,np.nan),cmap=cm,vmin=0,vmax=2,edgecolors='face',linewidth=.1);icon.set_aspect('equal');icon.set_xlim(0,40);icon.set_ylim(40,0);icon.axis('off')
 if i==1:icon.add_patch(Circle((20.5,20.5),2.8,fill=False,ec='black',lw=1))
 f.text(x-.012,y+h*.5,label,ha='right',va='center',fontproperties=reg)
 f.add_artist(FancyArrowPatch((x+w+.008,y+h*.5),(x+w+.061,y+h*.5),transform=f.transFigure,arrowstyle='-|>',mutation_scale=10,lw=1,color='#484B50'))
 outax=f.add_axes([x+w+.075,y,.033,h]);value=float(r[key]);outax.bar([0],[value],width=.6,color=color)
 outax.set_xlim(-.5,.5);outax.set_ylim(0,max(value*1.3,.01));outax.axis('off');outax.plot([-.5,.5],[0,0],c='black',lw=.75,clip_on=False)
 f.text(x+w+.12,y+h*.65,'Center site' if i==1 else 'Tissue mean',fontproperties=reg,va='center')
 f.text(x+w+.12,y+h*.15,f'{value:.3f}',fontproperties=mono,va='center')
# Shorten each plot slightly to clear the two-line row header.
for plotax in list(f.axes)[:8]:
 pos=plotax.get_position()
 plotax.set_position([pos.x0,pos.y0,pos.width,pos.height-.025])
for ext in ['png','pdf','svg']:f.savefig(O/f'Fig7_Developmental-recovery_icons-below-names_Full-wide.{ext}',dpi=200,facecolor=bg)
apc.mpl._fix_svg_fonts_for_illustrator(str(O/'Fig7_Developmental-recovery_icons-below-names_Full-wide.svg'))
(O/'icons_below_names_caption.txt').write_text((O/'caption_solid_lines.txt').read_text()+'Measurement miniatures show the same benchmark individual, F2_0346, at t = 120. Fields show V, blue-channel attenuation exp(−0.9U−0.05V), U²V, and kU²V, respectively. Field colors are scaled by each field’s spatial mean (range 0–2); U²V and kU²V therefore have identical spatial appearance. The circled location denotes the single-site measurement at grid coordinate (20,20). Numeric outputs are the saved measurement values; bars are schematic and independently scaled. These miniatures illustrate the observation operation and are not additional replicate-population results.\n')
