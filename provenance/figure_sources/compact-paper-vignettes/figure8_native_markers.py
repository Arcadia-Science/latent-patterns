from pathlib import Path
s=Path('outputs/compact-paper-vignettes/final_layout.py').read_text()
s=s.replace("c.set_position([.13,.21,.32,.26]);d.set_position([.62,.21,.32,.26])", """c.set_position([.13,.21,.32,.26]);d.set_position([.62,.21,.32,.26])
  for bar in c.containers[0]:
   x=bar.get_x()+bar.get_width()/2;y=bar.get_height()
   c.scatter([x],[y],s=38,facecolors='#FDF8F2',edgecolors='#484B50',linewidths=1.1,zorder=6)
   c.annotate(r'$\\approx 0$',(x,y),xytext=(0,10),textcoords='offset points',ha='center',va='bottom',fontsize=14,color='#484B50')""")
s=s.replace("f'{name}_aligned.{ext}'","f'{name}_native_markers.{ext}'")
exec(compile(s,__file__,'exec'))
p=Path('outputs/compact-paper-vignettes')
cap=(p/'Figure_8_block_examples_caption.txt').read_text()
cap=cap.replace('Near-zero native effects may be visually imperceptible.','Native additive effects are close to zero and their bars are barely visible at this scale. Outlined points mark the native coefficient estimates at their actual values; labels of ≈0 indicate their small magnitude, not exact zero.')
cap=cap.replace('at block widths 1, 5, and 40 native pixels','at block widths 1, 2, 4, 5, 8, 10, 20, and 40 native pixels')
(p/'Figure_8_native_markers_caption.txt').write_text(cap)
