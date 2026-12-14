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
save('Fig6_Association-evidence-and-replication_Artboard1')
