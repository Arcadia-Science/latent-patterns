from pathlib import Path
import numpy as np
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
ROOT=Path('outputs/compact-paper-vignettes')
BGNEW='#FDF8F2'
def gutters(fig):
 fig.set_facecolor(BGNEW)
 for a in fig.axes:a.set_facecolor(BGNEW)
 for rect in [(0,.515,1,.02),(.49,0,.02,1)]:
  fig.add_artist(Rectangle(rect[:2],rect[2],rect[3],transform=fig.transFigure,facecolor='white',edgecolor='none',zorder=-1))
def export(fig,name):
 for ext in ['png','svg','pdf']:fig.savefig(ROOT/f'{name}.{ext}',dpi=240,facecolor=BGNEW)
exec(Path(ROOT/'render_complementarity.py').read_text().rsplit("for ext in ['png','svg','pdf']:",1)[0])
for t in list(fig.texts):
 if t.get_text()=='Independent-effect architectures':t.set_text('Recovery with randomly sampled\nmeasurement panels');t.set_position((.12,.94));t.set_va('top')
 if '3 architectures' in t.get_text():t.set_position((.12,.875));t.set_text('3 independent-effect architectures · n = 250');t.set_fontsize(13)
 if 'fresh populations' in t.get_text():t.set_text('10 fresh populations · n = 250')
# Scatter titles and paired assay icons above them.
for a,title in zip(axes[1:3],['Original measurement','After fixed adjustment']):
 a.set_position([a.get_position().x0,.635,.15,.235]);a.set_title(title,fontsize=14,pad=12)
 for c,col in zip(a.collections,['#A9DDEB','#049CC9','#07566F']):c.set_color(col);c.set_alpha(.85)
axes[2].get_legend().remove()
axes[2].legend(frameon=False,fontsize=14,title=r'$D_v$-locus genotype',title_fontsize=14,loc='upper center',bbox_to_anchor=(.2,-.23),ncol=3,handletextpad=.15,columnspacing=.5)
z=np.load('outputs/turing-qtl/data/spatial_fields.npz');i=list(z['individual_ids']).index('F2_0346');u,v=z['fields'][i,-1].astype(float);m=z['mask']
for x,field,col,label in [(.59,u,'#3B9886','Mean U'),(.80,np.exp(-.45*u-.15*v),'#484B50','Green reflectance')]:
 ic=fig.add_axes([x,.905,.045,.045]);ic.imshow(np.where(m,field,np.nan),cmap=LinearSegmentedColormap.from_list('assay',[BGNEW,col]),interpolation='nearest');ic.axis('off');fig.text(x+.048,.924,r'$\rightarrow$ '+label,fontsize=12,va='center')
# Redraw validation in population counts, including Wilson intervals.
a=axes[4];a.clear();a.spines[['top','right']].set_visible(False)
rr=read('outputs/dv-complementarity-mechanism/primary_summary.csv')
for j,test in enumerate(['U','green','joint','residual']):
 r=next(r for r in rr if r['test']==test);val=f(r,'detections');lo=10*f(r,'Wilson_low');hi=10*f(r,'Wilson_high')
 a.bar(j,val,width=.6,color=[gray,gray,blue,purple][j]);a.errorbar(j,val,yerr=[[val-lo],[hi-val]],fmt='none',color='#484B50',lw=1,capsize=3);a.text(j,hi+.35,f'{int(val)}/10',ha='center',fontsize=14.5,fontfamily='Atkinson Hyperlegible Mono')
a.set(ylim=(0,10.8),yticks=[0,5,10],xticks=range(4),xticklabels=['Mean U','Green','Joint\npair','Fixed\nadjustment'],ylabel='Populations detecting $D_v$\n(out of 10)');numeric(a)
a=axes[5]
for line in a.lines:line.set_ydata(np.asarray(line.get_ydata())*20)
a.set(ylim=(-.6,21),yticks=[0,10,20],ylabel='Populations detecting $D_v$\n(out of 20)');numeric(a)
# Shared method key applies to both lower panels.
a.get_legend().remove()
from matplotlib.patches import Patch
fig.legend(handles=[Patch(color=gray,label='Single measurement'),Patch(color=blue,label='Joint pair'),Patch(color=purple,label='Fixed adjustment')],loc='lower center',bbox_to_anchor=(.53,.015),ncol=3,frameon=False,fontsize=14)
gutters(fig);export(fig,'Figure_7_updated')
plt.close(fig)
exec(Path(ROOT/'render_coarse.py').read_text().rsplit("for ext in ['png','svg','pdf']:",1)[0])
# Match actual colors in supplied Figure 6.
cs={'b':'#E68B81','Du':'#A13B15','Dv':'#049CC9','k':'#B1C8D4'}
for a in [fig.axes[3],fig.axes[5]]:
 for l,p in zip(a.lines,['b','k','Du','Dv']):l.set_color(cs[p])
a=fig.axes[3]
for l in a.lines:l.set_ydata(np.asarray(l.get_ydata())/5)
a.set(ylim=(-.6,21),yticks=[0,5,10,15,20],ylabel='Populations detecting locus\n(out of 20)')
h,l=a.get_legend_handles_labels();a.get_legend().remove();order=[0,2,3,1];a.legend([h[i] for i in order],[l[i] for i in order],ncol=4,frameon=False,fontsize=15,loc='upper center',bbox_to_anchor=(.5,-.25),handlelength=1.1,columnspacing=1)
for t in fig.texts:
 if t.get_text()=='Single readout: mean U²V':t.set_text('Locus detection from mean U²V');t.set_fontsize(16)
 if t.get_text()=='14-feature panel · phenotype only':t.set_text('Parameter prediction\nfrom 14 measurements');t.set_fontsize(16);t.set_weight('semibold');t.set_position((.78,.475));t.set_va('center')
 if t.get_text()=='Block width 5':t.set_text('Coarse effect = native effect − omitted effects\nBlock width 5');t.set_fontsize(13);t.set_position((.29,.465))
for a in fig.axes[:3]:a.images[0].set_cmap(LinearSegmentedColormap.from_list('joint_gray',[BGNEW,'#484B50']))
# Shared intensity key for the three displayed products.
cax=fig.add_axes([.18,.835,.17,.009]);cb=fig.colorbar(fig.axes[0].images[0],cax=cax,orientation='horizontal');cb.set_ticks([0,float(native[mask].max())]);cb.set_ticklabels(['Low','High']);cb.outline.set_visible(False);cb.ax.tick_params(length=0,labelsize=11,pad=2)
# Intensity key refers to the displayed U²V product.
gutters(fig);export(fig,'Figure_8_updated')
