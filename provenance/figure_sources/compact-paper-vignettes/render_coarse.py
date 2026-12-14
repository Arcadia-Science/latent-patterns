from pathlib import Path
s=Path('outputs/coarse-graining-section-figure/render.py').read_text()
s=s.replace("'b':'#F28360','k':'#7A77AB','Du':'#5088C5','Dv':'#3B9886'","'b':'#DA9085','k':'#B4CBD7','Du':'#964222','Dv':'#469BC6'")
exec(s.split("for ext in ['png','svg','pdf']:")[0])
O=Path('outputs/compact-paper-vignettes')
fig.text(.62,.925,'Single readout: mean U²V',fontsize=17,weight='semibold')
fig.axes[3].set_ylabel('Populations detecting locus (%)')
# Keep the response decomposition neutral so its colors do not imply parameter identity.
cc=fig.axes[4]
for barcontainer,color in zip(cc.containers,['#B9AFA7','#C3C3C3','#777777','#484B50']):
 for patch in barcontainer:patch.set_facecolor(color)
cc.get_legend().remove();cc.legend(frameon=False,fontsize=15,loc='upper center',bbox_to_anchor=(.5,-.13),ncol=2,columnspacing=.8,handlelength=1)
for ext in ['png','svg','pdf']:fig.savefig(O/f'Coarse-graining_vignette_Artboard1.{ext}',dpi=240,facecolor=bg)
