from pathlib import Path
exec(Path('outputs/figure-4-measurement-distributions/heatmap_updated_key_vector.py').read_text().split('f=plt.figure')[0])
f=plt.figure(figsize=(1000/72,1000/72),facecolor=bg);ax=f.add_axes([.205,.17,.535,.77]);strip=f.add_axes([.747,.17,.008,.77])
norm=PowerNorm(.5,0,1)
for j,c in enumerate(cs):
 cm=LinearSegmentedColormap.from_list('category',[bg,c['color']])
 for k in range(40):
  color=cm(norm(M[j,k])) if np.isfinite(M[j,k]) else '#E6DFD7'
  ax.add_patch(plt.Rectangle((k/40,j-.5),1/40,1,facecolor=color,edgecolor='none'))
 strip.add_patch(plt.Rectangle((0,j-.5),1,1,facecolor=c['color'],edgecolor='none'))
ax.set(xlim=(0,1),ylim=(49.5,-.5));strip.set(xlim=(0,1),ylim=(49.5,-.5));strip.axis('off')
ax.set_yticks(range(50),[f"{int(c['order']):02d} {lookup[c['measurement']]['label']}" for c in cs],fontsize=9)
ax.tick_params(axis='y',length=0,pad=12)
ax.set_xticks([0,.25,.5,.75,1],['0','.25','.50','.75','1']);ax.tick_params(axis='x',labelsize=14.5,length=5,width=.75)
ax.set_xlabel('Measurement value (scaled)',fontsize=15,labelpad=10,weight='medium')
for t in ax.get_xticklabels():t.set_fontfamily('Atkinson Hyperlegible Mono')
for sp in ax.spines.values():sp.set_visible(False)
for tick,c in zip(ax.get_yticklabels(),cs):
 if c['measurement'] in ['mean_u','mean_v','u_cv','dark_category','spotted_category','restricted_onset_delay']:tick.set_fontweight('bold')
wrapped=['Bulk molecular\ncharacterization','Optical imaging\nand spectroscopy','Quantitative\nfluorescence microscopy','Time-lapse\nmicroscopy','Activity-reporter\nimaging','Perturbation-response\nassays']
start=0
for group,title in zip(order,wrapped):
 n=sum(c['category']==group for c in cs)
 if start:ax.axhline(start-.5,color=bg,lw=2.5)
 f.text(.767,.17+.77*(1-(start+n/2)/50),title,fontsize=15,va='center',linespacing=1.2)
 start+=n
for j in constant:ax.text(.5,j,'Constant: all values = 0 (scaling undefined)',ha='center',va='center',fontsize=8,color='#68625C')
a=f.add_axes([.205,.09,.535,.02]);cm=LinearSegmentedColormap.from_list('freq',[bg,'#484B50'])
for k in range(256):a.add_patch(plt.Rectangle((k/256,0),1/256,1,facecolor=cm(k/255),edgecolor='none'))
a.set(xlim=(0,1),ylim=(0,1),yticks=[]);ticks=np.array([0,.01,.05,.1,.25,.5,1]);a.set_xticks(np.sqrt(ticks),['0','1','5','10','25','50','100']);a.tick_params(labelsize=14.5,length=3,width=.75)
for t in a.get_xticklabels():t.set_fontfamily('Atkinson Hyperlegible Mono')
a.set_xlabel('Frequency (scaled)',fontsize=15,labelpad=8,weight='medium')
for sp in a.spines.values():sp.set_visible(False)
for ext in ['svg','pdf','png']:f.savefig(O/f'figure_3_distribution_heatmap_matched_design.{ext}',dpi=240,facecolor=bg)
