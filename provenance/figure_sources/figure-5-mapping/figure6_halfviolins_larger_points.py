from pathlib import Path
p=Path('outputs/figure-5-mapping/style_2026.py')
ns={'__file__':str(p.resolve())};exec(p.read_text().rsplit("for ext in ['png','pdf','svg']",1)[0],ns)
globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
import re
out=Path('outputs/figure-5-mapping/artboard-1');out.mkdir(exist_ok=True)
def save(name):
 for ext in ['png','pdf','svg']:f.savefig(out/f'{name}.{ext}',dpi=200,facecolor=bg)
 path=out/f'{name}.svg';apc.mpl._fix_svg_fonts_for_illustrator(str(path));s=path.read_text();s=re.sub(r'(<text[^>]*style=")([^"]*Atkinson Hyperlegible Mono[^"]*)(")',lambda m:m[1]+m[2]+'; letter-spacing: -0.725px'+m[3],s);path.write_text(s)
for t in list(f.texts):t.remove()
# Artboard 1: 1000px square, full-width upper panel and two lower panels.
for ax in [a,strip,bars,cb.ax]:ax.set_visible(False)
for ax in [b,cax,d]:ax.set_visible(True)
f.set_size_inches(1000/72,1000/72)
b.set_position([.095,.585,.86,.34]);cax.set_position([.085,.095,.385,.325]);d.set_position([.595,.095,.375,.325])
# Template panel boundaries and gutters.
from matplotlib.lines import Line2D
f.add_artist(Line2D([.02,.98],[.5,.5],transform=f.transFigure,color='#B9AFA7',lw=1))
f.add_artist(Line2D([.5,.5],[.02,.48],transform=f.transFigure,color='#B9AFA7',lw=1))
for letter,x,y in [('A',.01,.965),('B',.01,.455),('C',.52,.455)]:f.text(x,y,letter,fontsize=38,color='#B9AFA7',fontweight='normal')
# Compact legends without reducing the guide's 15pt type.
cax.get_legend().remove();cax.legend(ncol=2,loc='upper left',fontsize=15,columnspacing=.7,handlelength=1,handletextpad=.4,borderaxespad=0)
d.get_legend().remove();d.legend(loc='upper left',fontsize=15,handlelength=1,handletextpad=.4,borderaxespad=0)
cax.set_xlabel('Individuals per population',fontproperties=medium)
d.set_xlabel('Individuals per population',fontproperties=medium)
for ax in [cax,d]:
 ax.set_xticks([100,250,500,1000]);ax.set_xticklabels(['100','250','500','1,000'],fontproperties=mono,rotation=35,ha='right')
# Place short labels inside the top panel.
for t in b.texts:
 if t.get_text()=='U production reference':t.set_text('U production reference')
# Density is estimated on log10 LOD, matching the displayed log axis.
def gaussian_kde(z):
 h=z.std(ddof=1)*len(z)**(-.2)
 return lambda grid: np.exp(-.5*((grid[:,None]-z[None,:])/h)**2).mean(axis=1)/(h*np.sqrt(2*np.pi))
from matplotlib.collections import PathCollection
for collection in list(b.collections):
 if isinstance(collection,PathCollection):collection.remove()
for line in list(b.lines):
 if len(line.get_xdata())==2 and line.get_linestyle()!='--':line.remove()
rng=np.random.default_rng(7)
for j in range(6):
 valid=np.isfinite(M[:,j]);values=M[valid,j];z=np.log10(values)
 grid=np.linspace(z.min(),z.max(),250);density=gaussian_kde(z)(grid);width=.34*density/density.max()
 b.fill_betweenx(10**grid,j-width,j,color='#B9AFA7',alpha=.65,linewidth=.8,edgecolor='#77736F')
 b.scatter(j+rng.uniform(.06,.29,len(values)),values,c=np.array([c['color'] for c in cs])[valid],s=30,alpha=.85,edgecolors='none',zorder=3)
 q=np.quantile(values,[.25,.5,.75]);b.plot([j,j],[q[0],q[2]],c='black',lw=2,zorder=4);b.plot([j-.045,j+.045],[q[1],q[1]],c='black',lw=2,zorder=4)
for name,l in [('expression_u','a'),('joint_U2V','k'),('mean_green','k')]:
 i=next(i for i,c in enumerate(cs) if c['measurement']==name);j=loci.index(l)
 b.scatter(j,M[i,j],s=44,fc='white',ec='#484B50',linewidth=.8,zorder=5)
b.set_xlim(-.55,5.55)
save('Fig6_Association-evidence-halfviolins_larger-points_Artboard1')
(out/'halfviolin_notes.txt').write_text('Panel A uses left half-violins estimated by Gaussian KDE on log10 LOD (Scott bandwidth), truncated at the observed minimum and maximum. Each violin is normalized to the same maximum width. Points at right show the 49 measurements, colored by assay category; black marks show median and IQR on the original LOD scale. Panels B and C are unchanged.\n')
