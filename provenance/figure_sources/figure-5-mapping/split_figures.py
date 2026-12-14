from pathlib import Path
p=Path('outputs/figure-5-mapping/style_2026.py')
ns={'__file__':str(p.resolve())};exec(p.read_text().rsplit("for ext in ['png','pdf','svg']",1)[0],ns)
globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
import re
out=Path('outputs/figure-5-mapping/split-figures');out.mkdir(exist_ok=True)
def save(name):
 for ext in ['png','pdf','svg']:f.savefig(out/f'{name}.{ext}',dpi=200,facecolor=bg)
 path=out/f'{name}.svg';apc.mpl._fix_svg_fonts_for_illustrator(str(path));s=path.read_text();s=re.sub(r'(<text[^>]*style=")([^"]*Atkinson Hyperlegible Mono[^"]*)(")',lambda m:m[1]+m[2]+'; letter-spacing: -0.725px'+m[3],s);path.write_text(s)
for t in list(f.texts):t.remove()
# Standalone matrix; retain 18pt row spacing and full-width typography.
for ax in [b,cax,d]:ax.set_visible(False)
f.set_size_inches(1000/72,1150/72)
a.set_position([.37,.13,.43,900/1150]);strip.set_position([.351,.13,.007,900/1150]);bars.set_position([.825,.13,.12,900/1150]);cb.ax.set_position([.37,.058,.43,.013])
save('Fig5_Association-profiles_Full-wide')
# Supporting panels, retaining identical plot widths and aligned axes.
for ax in [a,strip,bars,cb.ax]:ax.set_visible(False)
for ax in [b,cax,d]:ax.set_visible(True)
f.set_size_inches(1000/72,1150/72)
b.set_position([.12,.715,.80,.235]);cax.set_position([.12,.395,.80,.235]);d.set_position([.12,.075,.80,.235])
for letter,y in [('A',.965),('B',.645),('C',.325)]:f.text(.01,y,letter,fontsize=38,color='#B9AFA7',fontweight='normal')
save('Fig6_Association-evidence-and-replication_Full-wide')
(out/'captions.txt').write_text('Figure 5. Measurement choice changes the genetic effects recovered in the same population. Benchmark LOD scores across 50 measurements and six causal loci in 1,000 individuals. Rows follow the assay-category order in Figure 4. White dots mark permutation-adjusted p ≤ 0.05; marginal counts indicate detecting measurements per locus and detected loci per measurement. Colors in the side strip and bars indicate assay category. Gray indicates the constant measurement, whose LOD is not estimable. Color uses a logarithmic LOD scale. Calibration uses the original expanded endpoint observer family (threshold approximately 5.34).\n\nFigure 6. Measurement dependence extends to association evidence and persists across populations. (A) Benchmark LOD distributions across 49 estimable measurements, colored by assay category; black marks indicate median and interquartile range. The dashed line shows the benchmark threshold of approximately 5.34. (B) Mean causal loci recovered across 20 independent populations with nested samples of 100, 250, 500, and 1,000 individuals. Gray curves show all 50 measurements. Highlighted curves show mean ± between-population SD; the dashed black curve is the panel average. (C) LOD at k for mean U²V and green reflectance: points show populations, lines medians, and bands interquartile ranges. This axis is linear below LOD 1 and logarithmic above it. Replicate calibration in B–C spans markers, measurements, and developmental ages, unlike the endpoint calibration in A.\n')
