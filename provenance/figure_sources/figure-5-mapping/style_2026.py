from pathlib import Path
source=Path('outputs/figure-5-mapping/render.py')
ns={'__file__':str(source.resolve())};exec(source.read_text().split("for ext in ['png','pdf','svg']")[0],ns)
globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
from matplotlib.font_manager import FontProperties
O=Path('outputs/figure-5-mapping/arcadia-2026');O.mkdir(exist_ok=True)
f.set_size_inches(1000/72,2200/72)
for text in list(f.texts):text.remove()
a.set_position([.37,.51,.43,.41]);strip.set_position([.351,.51,.007,.41]);bars.set_position([.825,.51,.12,.41])
# Colorbar axes is the only axes not one of these plot objects.
cb.ax.set_position([.37,.475,.43,.007])
b.set_position([.12,.33,.80,.105]);cax.set_position([.12,.185,.80,.10]);d.set_position([.12,.04,.80,.10])
for letter,x,y in [('A',.01,.962),('B',.01,.449),('C',.01,.300),('D',.01,.154)]:f.text(x,y,letter,fontsize=38,color='#B9AFA7',fontweight='normal')
fontroot='/Users/ryanyork/Library/Fonts/'
regular=FontProperties(fname=fontroot+'AtkinsonHyperlegibleNext-Regular.ttf',size=15)
medium=FontProperties(fname=fontroot+'AtkinsonHyperlegibleNext-Medium.ttf',size=15)
mono=FontProperties(fname=fontroot+'AtkinsonHyperlegibleMono-Regular.ttf',size=14.5)
extra=FontProperties(fname=fontroot+'AtkinsonHyperlegibleNext-ExtraLight.ttf',size=15)
for ax in [a,b,bars,cax,d,cb.ax]:
 for t in ax.texts:t.set_fontproperties(extra);t.set_color('#484B50')
 for t in ax.get_xticklabels()+ax.get_yticklabels():t.set_fontproperties(mono)
 ax.xaxis.label.set_fontproperties(medium);ax.yaxis.label.set_fontproperties(medium)
 ax.tick_params(length=5,width=.75,pad=5)
 for sp in ax.spines.values():sp.set_linewidth(.75)
 if ax.get_legend():
  for t in ax.get_legend().get_texts():t.set_fontproperties(regular)
for t in a.get_yticklabels():t.set_fontproperties(regular)
a.tick_params(axis='y',length=0,pad=22);a.tick_params(axis='x',length=0)
for ax in [a,b]:
 for t in ax.get_xticklabels():t.set_fontproperties(regular)
# Remove the earlier small explanatory line; keep all explanations in the caption.
for t in list(b.texts):
 if 'One point per' in t.get_text():t.remove()
for t in list(cax.texts):t.remove()
cb.set_ticks([.03,.1,1,5.34,100,657]);cb.ax.set_xticklabels(['.03','.1','1','5.34','100','657'],fontproperties=mono);cb.ax.minorticks_off();cb.ax.tick_params(labelsize=14.5)
# Align marginal count annotation, with 18pt leading space above the heatmap.
for t in a.texts:
 if 'Measurements detecting' in t.get_text():t.set_y(-3.4)
 else:t.set_y(-1.7);t.set_fontproperties(mono)
# Editable SVG tracking matches -50/1000 em from the Numbers style.
for ext in ['png','pdf','svg']:f.savefig(O/f'Fig5_Measurement-discovery_Full-wide.{ext}',dpi=160,facecolor=bg)
apc.mpl._fix_svg_fonts_for_illustrator(str(O/'Fig5_Measurement-discovery_Full-wide.svg'))
p=O/'Fig5_Measurement-discovery_Full-wide.svg';s=p.read_text();import re
s=re.sub(r'(<text[^>]*style=")([^"]*Atkinson Hyperlegible Mono[^"]*)(")',lambda m:m[1]+m[2]+'; letter-spacing: -0.725px'+m[3],s);p.write_text(s)
(O/'style_notes.txt').write_text('2026 guide: 1000px full-width, height expanded to 2200px; panel letters Atkinson Hyperlegible Next Regular 38pt Chateau; body Regular15pt; axes Medium15pt; numeric ticks Atkinson Hyperlegible Mono14.5pt; callouts ExtraLight15pt Charcoal; axes .75pt ticks5px. No in-figure chart titles. SVG numeric tracking -0.725px (-50/1000em); PDF/PNG use default font tracking. Native AI styles/layers are not included.\n')
