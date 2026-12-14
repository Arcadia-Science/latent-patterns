"""Summaries and figures for addendum 1 (PROTOCOL_ADDENDUM_1.txt) from the outputs of extend.py."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--data', type=Path, default=Path('evidence/k-measurement-mechanism'))
parser.add_argument('--figures', type=Path, default=Path('build/k-measurement-figures'))
args = parser.parse_args()
args.figures.mkdir(parents=True, exist_ok=True)
D = args.data

INK, MUTED = '#243A35', '#8A9590'
SERIES = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100']
OUTCOMES = ['native', 'variance', 'covariance', 'coarse']
OUTCOME_LABELS = {'native': 'Native mean(U²V)', 'variance': 'Omitted variance term',
                  'covariance': 'Omitted covariance term', 'coarse': 'Coarse measurement'}
LOCUS_LABELS = {'Du': r'$D_u$', 'Dv': r'$D_v$', 'k': 'k', 'b': 'b'}
WIDTHS = [1, 2, 4, 5, 8, 10, 20, 40]
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'text.color': INK, 'axes.labelcolor': INK,
                     'axes.edgecolor': MUTED, 'xtick.color': INK, 'ytick.color': INK, 'axes.spines.top': False,
                     'axes.spines.right': False, 'pdf.fonttype': 42, 'svg.fonttype': 'none'})


def save(fig, name):
    for ext in ['png', 'pdf', 'svg']:
        fig.savefig(args.figures / f'{name}.{ext}', dpi=180)
    plt.close(fig)


def spearman(x, y):
    return np.corrcoef(pd.Series(x).rank(), pd.Series(y).rank())[0, 1]


# 1. Coefficient decomposition
c = pd.read_csv(D / 'coefficient_decomposition.csv')
summary = []
for (locus, effect, width), g in c.groupby(['locus', 'effect', 'block_width'], sort=False):
    row = dict(locus=locus, effect=effect, block_width=width, max_abs_identity_residual=g.identity_residual.abs().max())
    for o in OUTCOMES:
        row |= {f'{o}_mean': g[o].mean(), f'{o}_median': g[o].median(), f'{o}_sd': g[o].std(), f'{o}_positive': int((g[o] > 0).sum())}
    summary.append(row)
pd.DataFrame(summary).to_csv(D / 'coefficient_decomposition_summary.csv', index=False)

fig, axes = plt.subplots(2, 4, figsize=(16, 7.6), sharex=True)
fig.subplots_adjust(left=.07, right=.98, top=.83, bottom=.2, wspace=.38, hspace=.3)
fig.text(.07, .945, 'Where the coarse genetic effects come from', fontsize=19, weight='bold')
fig.text(.07, .9, 'Raw-scale marker coefficients: native = coarse + omitted variance term + omitted covariance term, exactly, '
         'for every coefficient', fontsize=11)
x = np.arange(len(WIDTHS))
for row, effect in enumerate(['additive', 'dominance']):
    for col, locus in enumerate(['Du', 'Dv', 'k', 'b']):
        ax = axes[row, col]
        g = c[(c.locus == locus) & (c.effect == effect)]
        ax.axhline(0, color=MUTED, lw=.7)
        for o, colour in zip(OUTCOMES, SERIES):
            wide = g.pivot(index='population', columns='block_width', values=o)[WIDTHS]
            for _, values in wide.iterrows():
                ax.plot(x, values, color=colour, lw=.5, alpha=.18)
            ax.plot(x, wide.mean(), 'o-', color=colour, lw=2, ms=4.5, label=OUTCOME_LABELS[o])
        ax.set_title(f'{LOCUS_LABELS[locus]} marker, {effect}', loc='left', weight='bold', fontsize=11)
        ax.set_xticks(x, WIDTHS)
        if row == 1:
            ax.set_xlabel('Block width (native pixels)')
        if col == 0:
            ax.set_ylabel(f'{effect.capitalize()} effect (raw U²V units)')
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, frameon=False, fontsize=10, ncol=4, loc='lower left', bbox_to_anchor=(.065, .065))
fig.text(.07, .03, 'Lines: mean across 20 populations (n=250 each); faint lines: individual populations. '
         'Width 1 is the native measurement, so both omitted terms are zero there. Panels have independent y-axes.', fontsize=9)
save(fig, 'k_coefficient_decomposition')

# 2. Grid offsets
m = pd.read_csv(D / 'grid_offset_mapping.csv')
m = m[m.locus.isin(['k', 'Du', 'Dv'])]
m['offset'] = m.offset_row.astype(str) + ',' + m.offset_col.astype(str)
recovery = (m.groupby(['block_width', 'offset_row', 'offset_col', 'locus'])
            .agg(recovered=('detected', 'sum'), mean_lod=('lod', 'mean'), mean_additive=('additive', 'mean'),
                 mean_dominance=('dominance', 'mean')).reset_index())
recovery.to_csv(D / 'grid_offset_recovery.csv', index=False)
per_population = m.groupby(['block_width', 'locus', 'population']).detected.agg(['sum', 'size']).reset_index()
rows = []
for (w, locus), g in recovery.groupby(['block_width', 'locus']):
    p = per_population[(per_population.block_width == w) & (per_population.locus == locus)]
    rows.append(dict(block_width=w, locus=locus, offsets=len(g), min_recovered=g.recovered.min(),
                     median_recovered=g.recovered.median(), max_recovered=g.recovered.max(),
                     populations_all_offsets=int((p['sum'] == p['size']).sum()), populations_no_offset=int((p['sum'] == 0).sum()),
                     populations_some_offsets=int(((p['sum'] > 0) & (p['sum'] < p['size'])).sum()),
                     min_mean_lod=g.mean_lod.min(), max_mean_lod=g.mean_lod.max(),
                     min_mean_additive=g.mean_additive.min(), max_mean_additive=g.mean_additive.max()))
offset_summary = pd.DataFrame(rows)
offset_summary.to_csv(D / 'grid_offset_summary.csv', index=False)

loci = ['k', 'Du', 'Dv']
fig, axes = plt.subplots(2, 3, figsize=(15, 8.4), sharey='row')
fig.subplots_adjust(left=.07, right=.98, top=.83, bottom=.17, wspace=.12, hspace=.42)
fig.text(.07, .945, 'Shifting the block grid moves recovery by a few populations at most', fontsize=19, weight='bold')
fig.text(.07, .9, 'Every integer grid offset (w² repeated acquisitions of the same organisms); '
         'genome-wide 999-permutation family per acquisition, p ≤ 0.05', fontsize=11)
rng = np.random.default_rng(0)
for col, w in enumerate([2, 4, 5]):
    ax = axes[0, col]
    for i, (locus, colour) in enumerate(zip(loci, SERIES)):
        r = recovery[(recovery.block_width == w) & (recovery.locus == locus)]
        ax.scatter(i + rng.uniform(-.18, .18, len(r)), r.recovered, s=36, color=colour, edgecolor='white', lw=.8, zorder=3)
        origin = r[(r.offset_row == 0) & (r.offset_col == 0)].recovered.iloc[0]
        ax.plot([i - .3, i + .3], [origin, origin], color=INK, lw=1.5)
    ax.set_xticks(range(3), [LOCUS_LABELS[l] for l in loci])
    ax.set_ylim(-1, 21)
    ax.set_title(f'Width {w}: {w * w} offsets', loc='left', weight='bold', fontsize=11)
    ax.grid(axis='y', alpha=.2)
    ax = axes[1, col]
    s = offset_summary[offset_summary.block_width == w].set_index('locus').loc[loci]
    bottom = np.zeros(3)
    for key, label, colour in [('populations_all_offsets', 'Every offset', SERIES[0]),
                               ('populations_some_offsets', 'Some offsets', SERIES[3]),
                               ('populations_no_offset', 'No offset', '#c9ccc9')]:
        ax.bar(range(3), s[key], .6, bottom=bottom, color=colour, edgecolor='white', lw=2, label=label)
        for i, (value, base) in enumerate(zip(s[key], bottom)):
            if value:
                ax.text(i, base + value / 2, str(int(value)), ha='center', va='center', fontsize=9, color=INK)
        bottom += s[key].to_numpy()
    ax.set_xticks(range(3), [LOCUS_LABELS[l] for l in loci])
axes[0, 0].set_ylabel('Populations detecting (of 20)\nper offset')
axes[1, 0].set_ylabel('Populations (of 20)')
axes[1, 0].legend(frameon=False, fontsize=9, loc='upper left', bbox_to_anchor=(0, -.1), ncol=3)
fig.text(.07, .015, 'Top: dots are offsets, bar marks the origin offset used in the main sweep. Bottom: populations detecting the locus '
         'at every, some or no offset.\nThis per-acquisition family matches the main sweep\'s genome-only p values, '
         'not its genome × 10 family.', fontsize=9, ha='left')
save(fig, 'k_grid_offsets')

# 3. Spacing
s = pd.read_csv(D / 'spacing.csv')
classes = ['patterned', 'ambiguous', 'patternless']
class_rows = []
for factor in ['Dv_genotype', 'Du_genotype']:
    for genotype, g in s.groupby(factor):
        class_rows.append(dict(factor=factor, Du_genotype=genotype if factor == 'Du_genotype' else 'all',
                               Dv_genotype=genotype if factor == 'Dv_genotype' else 'all', organisms=len(g),
                               **{c: int((g.pattern_class == c).sum()) for c in classes}))
for (du, dv), g in s.groupby(['Du_genotype', 'Dv_genotype']):
    class_rows.append(dict(factor='Du_x_Dv', Du_genotype=du, Dv_genotype=dv, organisms=len(g),
                           **{c: int((g.pattern_class == c).sum()) for c in classes}))
pd.DataFrame(class_rows).to_csv(D / 'spacing_classes.csv', index=False)

patterned = s[s.pattern_class == 'patterned']
genotype_rows = []
for (du, dv), g in patterned.groupby(['Du_genotype', 'Dv_genotype']):
    per_population = g.groupby('population').spacing.median()
    genotype_rows.append(dict(summary='Du_x_Dv', Du_genotype=du, Dv_genotype=dv, organisms=len(g),
                              median=g.spacing.median(), q25=g.spacing.quantile(.25), q75=g.spacing.quantile(.75),
                              population_median_min=per_population.min(), population_median_max=per_population.max()))
for locus, marker_column in [('Du', 'Du_genotype'), ('Dv', 'Dv_genotype')]:
    coefficients = []
    for rep, g in patterned.groupby('population'):
        genotype = g[marker_column].to_numpy()
        x = np.c_[np.ones(len(g)), genotype - 1., genotype == 1]
        coefficients.append(np.linalg.lstsq(x, g.spacing.to_numpy(), rcond=None)[0][1:])
    coefficients = np.array(coefficients)
    for j, effect in enumerate(['additive', 'dominance']):
        genotype_rows.append(dict(summary=f'{locus}_{effect}_coefficient', populations=len(coefficients),
                                  mean=coefficients[:, j].mean(), sd=coefficients[:, j].std(ddof=1),
                                  populations_positive=int((coefficients[:, j] > 0).sum())))
genotype_table = pd.DataFrame(genotype_rows)
for column in ['Du_genotype', 'Dv_genotype', 'organisms', 'populations', 'populations_positive']:
    genotype_table[column] = genotype_table[column].astype('Int64')
genotype_table.to_csv(D / 'spacing_genotype.csv', index=False)

d = pd.read_csv(D / 'decomposition.csv')
d['omitted_total'] = d.moment - d.coarse
d = d.merge(patterned[['population', 'individual_index', 'spacing']], on=['population', 'individual_index'])
term_rows = []
for w in WIDTHS[1:]:
    for term in ['variance_term', 'covariance_term', 'omitted_total']:
        rho = np.array([spearman(g.spacing, g[term]) for _, g in d[d.block_width == w].groupby('population')])
        term_rows.append(dict(block_width=w, term=term, populations=len(rho), median_spearman=np.median(rho),
                              min_spearman=rho.min(), max_spearman=rho.max(), populations_positive=int((rho > 0).sum())))
terms = pd.DataFrame(term_rows)
terms.to_csv(D / 'spacing_omitted_terms.csv', index=False)

fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.9), gridspec_kw={'width_ratios': [1, 1.1, 1.25]})
fig.subplots_adjust(left=.06, right=.98, top=.76, bottom=.2, wspace=.32)
fig.text(.06, .935, 'Pattern spacing tracks the diffusion genotypes (exploratory)', fontsize=19, weight='bold')
fig.text(.06, .885, 'Characteristic spacing from the radially averaged power spectrum of U at age 120; '
         'prominence ≥ 0.5 decades, criterion fixed before analysis', fontsize=11)
ax = axes[0]
labels, patternless = [], []
for factor, name in [('Dv_genotype', r'$D_v$'), ('Du_genotype', r'$D_u$')]:
    for genotype, g in s.groupby(factor):
        labels.append(f'{name} {genotype}')
        patternless.append([(g.pattern_class == c).sum() for c in classes])
patternless = np.array(patternless)
left = np.zeros(len(labels))
for j, (c_name, colour) in enumerate(zip(classes, [SERIES[0], SERIES[3], '#c9ccc9'])):
    ax.barh(range(len(labels)), patternless[:, j], left=left, color=colour, edgecolor='white', lw=2, label=c_name)
    left += patternless[:, j]
for i, n in enumerate(patternless[:, 2]):
    ax.text(left[i] + 30, i, f'{n} patternless', va='center', fontsize=8.5, color=INK)
ax.set_yticks(range(len(labels)), labels)
ax.invert_yaxis()
ax.set_xlim(0, left.max() * 1.45)
ax.set_xlabel('Organisms (5,000 total)')
ax.set_title('A  Classification by genotype', loc='left', weight='bold', fontsize=11)
ax.legend(frameon=False, fontsize=8.5, loc='lower right')
ax = axes[1]
for i, dv in enumerate([0, 1, 2]):
    for j, du in enumerate([0, 1, 2]):
        g = patterned[(patterned.Du_genotype == du) & (patterned.Dv_genotype == dv)].spacing
        position = j + (i - 1) * .22
        ax.plot([position, position], g.quantile([.25, .75]), color=SERIES[i], lw=2.5)
        ax.plot(position, g.median(), 'o', color=SERIES[i], ms=7, mec='white', mew=1.5,
                label=f'{LOCUS_LABELS["Dv"]} genotype {dv}' if j == 0 else None)
ax.set_xticks(range(3), [f'{LOCUS_LABELS["Du"]} {g}' for g in range(3)])
ax.set_ylabel('Spacing (native pixels)')
ax.set_title('B  Spacing by genotype (median, IQR)', loc='left', weight='bold', fontsize=11)
ax.legend(frameon=False, fontsize=8.5, loc='upper left')
ax.grid(axis='y', alpha=.2)
ax = axes[2]
for term, colour, label in [('variance_term', SERIES[0], 'Variance term'), ('covariance_term', SERIES[1], 'Covariance term'),
                            ('omitted_total', SERIES[2], 'Total omitted (native − coarse)')]:
    t = terms[terms.term == term]
    xs = np.arange(len(t))
    ax.fill_between(xs, t.min_spearman, t.max_spearman, color=colour, alpha=.15, lw=0)
    ax.plot(xs, t.median_spearman, 'o-', color=colour, lw=2, ms=4.5, label=label)
ax.axhline(0, color=MUTED, lw=.7)
ax.set_xticks(range(len(WIDTHS) - 1), WIDTHS[1:])
ax.set_xlabel('Block width (native pixels)')
ax.set_ylabel('Within-population Spearman ρ with spacing')
ax.set_ylim(-1.02, 1.02)
ax.set_title('C  Spacing vs omitted terms', loc='left', weight='bold', fontsize=11)
ax.legend(frameon=False, fontsize=8.5, loc='center right')
fig.text(.06, .06, f'B, C: patterned organisms only ({len(patterned):,} of {len(s):,}). C: median across 20 populations; band spans the '
         'population range. Co-variation among outputs of the same organisms; not a mediation analysis.', fontsize=9)
save(fig, 'k_spacing')
print(offset_summary.to_string(index=False))
print(terms[terms.block_width.isin([4, 5])].to_string(index=False))
print(genotype_table.to_string(index=False))
