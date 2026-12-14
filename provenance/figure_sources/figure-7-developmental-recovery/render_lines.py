import os
os.environ['MPLCONFIGDIR']='/tmp/patternqtl-mpl'
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
import arcadia_pycolor as apc
apc.mpl.setup(font_dirpath='/Users/ryanyork/Library/Fonts')
plt.rcParams.update({'font.family':'Atkinson Hyperlegible Next','svg.fonttype':'none','pdf.fonttype':42})
O=Path(__file__).parent;bg='#FCF8F3';fp='/Users/ryanyork/Library/Fonts/'
reg=FontProperties(fname=fp+'AtkinsonHyperlegibleNext-Regular.ttf',size=15);medium=FontProperties(fname=fp+'AtkinsonHyperlegibleNext-Medium.ttf',size=15);mono=FontProperties(fname=fp+'AtkinsonHyperlegibleMono-Regular.ttf',size=14.5);semi=FontProperties(fname=fp+'AtkinsonHyperlegibleNext-SemiBold.ttf',size=17)
rows=list(csv.DictReader(open('outputs/developmental-recovery-section/age_measurement_locus_recovery.csv')));lookup={(int(r['n']),r['measurement'],r['locus'],int(float(r['age']))):int(r['detected_populations']) for r in rows if r['available']=='True'}
loci=['a','b','Du','Dv','k','mu'];ticks=['a','b',r'$D_U$',r'$D_V$','k','μ'];times=np.arange(0,121,5)
traits=['mean_v','single_point_blue','joint_U2V','activity_mean'];names=['Mean V concentration','Single-point blue reflectance','Mean U²V','Mean reaction activity']
f=plt.figure(figsize=(1000/72,1100/72),facecolor=bg)
colors=['#5088C5','#F28360','#3B9886','#7A77AB','#F7B846','#F898AE'];styles=['-','--','-.',':','--','-']
for col,n in enumerate([250,1000]):f.text(.305+col*.465,.959,f'n = {n:,}',ha='center',fontproperties=mono)
for i,(trait,name) in enumerate(zip(traits,names)):
 top=.89-i*.205
 f.text(.012,top+.03,chr(65+i),fontsize=38,color='#B9AFA7')
 f.text(.085,top+.037,name,fontproperties=semi)
 for col,n in enumerate([250,1000]):
  ax=f.add_axes([.105+col*.465,top-.132,.39,.132],facecolor=bg)
  M=np.array([[lookup[n,trait,l,int(t)] for t in times] for l in loci])
  for j,l in enumerate(loci):
   ax.plot(times,M[j],color=colors[j],ls=styles[j],lw=1.5,label=ticks[j],marker=['o','s','^','v','D','x'][j],ms=3,markevery=(j%3,4),alpha=.95)
  ax.set_xlim(0,120);ax.set_ylim(-1,21)
  ax.set_yticks([0,10,20]);ax.set_yticklabels(['0','10','20'],fontproperties=mono)
  ax.set_xticks([0,20,40,60,80,100,120]);ax.set_xticklabels(['0','20','40','60','80','100','120'],fontproperties=mono)
  ax.tick_params(length=5,width=.75,pad=5)
  for sp in ['top','right']:ax.spines[sp].set_visible(False)
  for sp in ['left','bottom']:ax.spines[sp].set_linewidth(.75)
  if col==0:ax.set_ylabel('Populations detecting locus',fontproperties=medium)
  if i==3:ax.set_xlabel('Developmental time (model units)',fontproperties=medium,labelpad=10)
  if i==0 and n==250:assert M[:,1].tolist()==[20,20,0,0,17,20] and M[:,-1].tolist()==[0,11,20,20,3,7]
  if i==1 and n==1000:assert M[:,1].tolist()==[20,20,0,0,0,20] and M[:,-1].tolist()==[0,1,15,1,0,0]
  if i==2:assert np.all(M==np.array([0,20,0,0,20,0])[:,None])
  if i==3:assert np.all(M==np.array([0,20,0,0,0,0])[:,None])
handles,legend_labels=ax.get_legend_handles_labels()
f.legend(handles,legend_labels,loc='lower center',bbox_to_anchor=(.5,.025),ncol=6,frameon=False,prop=reg,handlelength=2.3,columnspacing=1.5,title='Locus affecting parameter',title_fontproperties=semi)
for ext in ['png','pdf','svg']:f.savefig(O/f'Fig7_Developmental-recovery_lines_Full-wide.{ext}',dpi=200,facecolor=bg)
apc.mpl._fix_svg_fonts_for_illustrator(str(O/'Fig7_Developmental-recovery_lines_Full-wide.svg'))
(O/'caption_lines.txt').write_text('Figure 7. Developmental timing changes which genetic effects a measurement reveals. Each line plot shows the number of independently simulated populations detecting each causal locus at 25 ages from t = 0 to 120 (20 populations per condition). Columns compare nested samples of 250 and 1,000 individuals from the same populations. Rows show (A) mean V concentration, (B) single-point blue reflectance, (C) mean U²V, and (D) mean reaction activity. Locus labels identify the affected process parameter, not a parameter inferred by mapping. Locus colors and line styles are consistent across panels. All panels use the same 0–20 vertical scale and permutation correction across markers, measurements, and developmental ages. Overlapping trajectories are retained at their exact values; line styles and staggered markers help distinguish them. Mean V changes its detected-locus profile at n = 250, while larger samples retain detection of a at the endpoint in 19 of 20 populations. Single-point blue reflectance at n = 1,000 falls from a mean of 3.00 recovered loci at t = 5 to 0.85 at t = 120. Mean U²V and reaction activity retain their respective b+k and b-only profiles at every age in both sample sizes. Initial states are near each individual’s parameter-dependent homogeneous equilibrium, so early association does not necessarily reflect spatial pattern formation.\n')
