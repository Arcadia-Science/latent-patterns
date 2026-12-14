from pathlib import Path
# Reuse verified plotting/data definitions without re-exporting the six-panel figure.
s=Path('outputs/section3-complementarity-figure/render_arcadia.py').read_text()
exec(s.split("for ext in ['png','svg','pdf']:")[0])
# Axes: A, B raw, B adjusted, C responses, D validation, E background, F noise.
axes=list(fig.axes)
for scatter_axis in axes[1:3]:
 for collection in scatter_axis.collections:collection.set_sizes([18])
for a in [axes[3],axes[6]]:a.remove()
for t in list(fig.texts):t.remove()
axes[0].set_position([.12,.59,.33,.31])
axes[1].set_position([.59,.59,.15,.31])
axes[2].set_position([.80,.59,.15,.31])
axes[4].set_position([.12,.13,.33,.31])
axes[5].set_position([.61,.13,.33,.31])
for letter,x,y in [('A',.03,.97),('B',.52,.97),('C',.03,.51),('D',.52,.51)]:fig.text(x,y,letter,fontsize=38,color='#B9AFA7',va='top',weight='normal')
axes[2].get_legend().remove()
handles,labels=axes[2].get_legend_handles_labels()
axes[2].legend(handles,labels,frameon=False,fontsize=15,loc='upper center',bbox_to_anchor=(.40,-.19),ncol=3,handletextpad=.2,columnspacing=.6)
axes[5].legend(frameon=False,fontsize=15,loc='lower left',bbox_to_anchor=(.30,.15))
axes[5].set_xlabel('b and μ genetic-effect\nmultiplier',fontsize=15,weight='medium')
for ext in ['png','svg','pdf']:fig.savefig(O/f'Fig_Section3_Complementarity_four-panel_larger-points_Artboard1.{ext}',dpi=240,facecolor=BG)
import xml.etree.ElementTree as ET
svg=O/'Fig_Section3_Complementarity_four-panel_larger-points_Artboard1.svg'
ET.register_namespace('', 'http://www.w3.org/2000/svg')
tree=ET.parse(svg)
for node in tree.iter():
 if node.tag.endswith('text') and 'Mono' in node.attrib.get('style',''):node.set('style',node.attrib['style']+'; letter-spacing: -0.725px')
tree.write(svg,encoding='utf-8',xml_declaration=True)
