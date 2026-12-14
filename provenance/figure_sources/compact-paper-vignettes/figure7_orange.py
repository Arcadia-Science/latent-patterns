from pathlib import Path
s=Path('outputs/compact-paper-vignettes/final_layout.py').read_text()
s=s.replace("aa[2].get_legend().remove()\n  aa[2].legend(frameon=False,fontsize=14,loc='upper center',bbox_to_anchor=(.1,-.17),ncol=3,handletextpad=.15,columnspacing=.5,title=r'$D_v$ genotype',title_fontsize=14)","aa[2].get_legend().remove()\n  for a,col in zip(aa[1:3],['#F28360','#C99E90']):\n   for points in a.collections:points.set_color(col);points.set_alpha(.80)")
s=s.replace("f'{name}_aligned.{ext}'","f'{name}_orange_points.{ext}'")
exec(compile(s,__file__,'exec'))
p=Path('outputs/compact-paper-vignettes')
cap=(p/'Figure_7_caption.txt').read_text()
start=cap.index('(B)');end=cap.index('(C)')
cap=cap[:start]+'''(B) Pilot mean U versus green reflectance before and after the fixed linear adjustment R = green + 0.258706831762 mean U. Orange points represent individuals in the original measurement; a muted orange denotes adjusted reflectance. Color distinguishes the two readouts and does not encode a quantitative scale. The adjustment removes the linear variation shared with mean U; genotype is not encoded in this panel. Vertical scales differ. This retrospective visualization illustrates the measurement relationship; genetic recovery is evaluated separately in C and D.\n\n'''+cap[end:]
(p/'Figure_7_orange_points_caption.txt').write_text(cap)
