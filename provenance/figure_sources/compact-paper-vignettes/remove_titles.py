from pathlib import Path
s=Path('outputs/compact-paper-vignettes/add_block_examples.py').read_text()
# Apply title removal immediately before each figure is exported.
old="for ext in ['png','svg','pdf']:fig.savefig(ROOT/f'{name}.{ext}',dpi=240,facecolor=BGNEW)"
new="""for a in fig.axes:a.set_title('')
 for t in list(fig.texts):
  if t.get_text().startswith(('Recovery with randomly sampled', 'Average U and V within blocks,', 'Locus detection from mean', 'Parameter prediction\\nfrom 14')):t.remove()
 name = 'Figure_7_no_titles' if name == 'Figure_7_updated' else 'Figure_8_no_titles'
 for ext in ['png','svg','pdf']:fig.savefig(ROOT/f'{name}.{ext}',dpi=240,facecolor=BGNEW)"""
# The shared export function is declared in update_figures.py, which is loaded by the runner.
update=Path('outputs/compact-paper-vignettes/update_figures.py').read_text().replace(old,new)
s=s.replace("s=Path('outputs/compact-paper-vignettes/update_figures.py').read_text()", 's='+repr(update))
exec(compile(s,__file__,'exec'))
