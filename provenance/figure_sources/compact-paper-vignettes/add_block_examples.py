from pathlib import Path
s=Path('outputs/compact-paper-vignettes/update_figures.py').read_text()
exec(s.replace("gutters(fig);export(fig,'Figure_8_updated')","gutters(fig)"))
# Treat tested acquisition widths as discrete conditions, allowing legible thumbnails.
plot_axes=[fig.axes[3],fig.axes[5]]
cm=LinearSegmentedColormap.from_list('joint_gray',[BGNEW,'#484B50'])
fields=[]
for w in widths:
 u=U.copy();v=V.copy()
 for y in range(0,40,w):
  for x in range(0,40,w):
   sl=np.s_[y:y+w,x:x+w];m=mask[sl]
   if m.any():u[sl]=u[sl][m].mean();v[sl]=v[sl][m].mean()
 fields.append(np.where(mask,u*u*v,np.nan))
for a,bottom,thumb_y,label_y in zip(plot_axes,[.66,.21],[.601,.151],[.568,.118]):
 a.set_position([.62,bottom,.32,.90-bottom if bottom>.5 else .44-bottom])
 for line in a.lines:line.set_xdata(np.arange(len(widths)))
 a.set_xscale('linear');a.set_xlim(-.3,7.3);a.set_xticks(range(8),labels=widths);a.set_xlabel('')
 for t in a.get_xticklabels():t.set_fontfamily('Atkinson Hyperlegible Mono')
 for j,field in enumerate(fields):
  xpos=.62+.32*((j+.3)/7.6)
  ia=fig.add_axes([xpos-.018,thumb_y,.036,.036]);ia.imshow(field,cmap=cm,vmin=0,vmax=native[mask].max(),interpolation='nearest');ia.axis('off')
 fig.text(.78,label_y,'Block width (native pixels)',ha='center',fontsize=15,weight='medium')
a=plot_axes[0];a.get_legend().remove();h,l=a.get_legend_handles_labels();order=[0,2,3,1]
fig.legend([h[i] for i in order],[l[i] for i in order],loc='center',bbox_to_anchor=(.78,.544),ncol=4,frameon=False,fontsize=14,handlelength=1,columnspacing=.8)
export(fig,'Figure_8_block_examples')
cap=(ROOT/'Figure_8_caption.txt').read_text().replace('Lines connect tested block widths on a logarithmic axis.','Lines connect tested block widths displayed as equally spaced acquisition conditions. Thumbnails below panels B and D show the coarse U²V product for the same illustrative tissue as panel A, using its shared intensity scale. In D, these thumbnails indicate acquisition resolution; parameter prediction uses all 14 features, not U²V alone.')
(ROOT/'Figure_8_block_examples_caption.txt').write_text(cap)
