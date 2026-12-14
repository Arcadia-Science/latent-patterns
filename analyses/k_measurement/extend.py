"""Addendum 1 computations: coefficient decomposition, grid offsets, pattern spacing.

Follows evidence/k-measurement-mechanism/PROTOCOL_ADDENDUM_1.txt. Remeasures the saved
age-120 fields of the 20 E1 populations at their historical n=250 subsets; no simulations.
"""
import os
for key in ['OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ[key] = '1'
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / 'data/raw/extended-panel-validation/populations'
EVIDENCE = ROOT / 'evidence/k-measurement-mechanism'
LOCI = ['a', 'b', 'Du', 'Dv', 'k', 'mu']
MARKERS = dict(zip(LOCI, [29, 239, 449, 659, 834, 964]))
WIDTHS = [1, 2, 4, 5, 8, 10, 20, 40]
OFFSET_WIDTHS = [2, 4, 5]
DECOMPOSITION_LOCI = ['Du', 'Dv', 'k', 'b']
OUTCOMES = {'native': 'moment', 'variance': 'variance_term', 'covariance': 'covariance_term', 'coarse': 'coarse'}
PERMUTATIONS = 999
# Spacing criterion, fixed in the addendum.
FFT_SIZE = 128
BAND = (1 / 20, 1 / 2)
MIN_CV = 0.01
MIN_PROMINENCE = 0.5
COMPETING_RATIO = 0.5


def design(genotype):
    """Intercept, additive (G-1) and dominance (G==1) columns, as in run.py."""
    g = genotype.astype(float)
    return np.c_[np.ones(len(g)), g - 1, genotype == 1]


def load(rep):
    z = np.load(RAW / f'population_{rep:02}.npz')
    fields = np.load(RAW / f'endpoint_fields_{rep:02}.npz')
    ix = np.load(RAW / f'mapping_{rep:02}_n250.npz')['selected_indices']
    u, v = fields['fields'][ix].astype(float).transpose(1, 0, 2)
    return ix, z['genotypes'][ix], u, v, fields['mask']


def coefficient_decomposition(rep, ix, genotypes, decomposition):
    rows = []
    d = decomposition[decomposition.population == rep]
    for width, block in d.groupby('block_width'):
        assert np.array_equal(block.individual_index.to_numpy(), ix)
        y = block[list(OUTCOMES.values())].to_numpy()
        for locus in DECOMPOSITION_LOCI:
            coef = np.linalg.lstsq(design(genotypes[:, MARKERS[locus]]), y, rcond=None)[0]
            for effect, row in [('additive', coef[1]), ('dominance', coef[2])]:
                values = dict(zip(OUTCOMES, row))
                residual = values['native'] - values['variance'] - values['covariance'] - values['coarse']
                rows.append(dict(population=rep, block_width=width, locus=locus, marker=MARKERS[locus], effect=effect,
                                 **values, identity_residual=residual))
    return rows


def offset_measurement(u, v, mask, width, r, c):
    """Area-weighted coarse U^2V with the block grid shifted by r rows and c columns."""
    height, breadth = -(-(40 + r) // width) * width, -(-(40 + c) // width) * width
    padded_mask = np.zeros((height, breadth), bool)
    padded_mask[r:r + 40, c:c + 40] = mask
    counts = padded_mask.reshape(height // width, width, breadth // width, width).sum((1, 3))
    good = counts > 0
    weights = counts[good] / mask.sum()

    def block(x):
        a = np.zeros((len(x), height, breadth))
        a[:, padded_mask] = x
        return a.reshape(len(x), height // width, width, breadth // width, width).sum((2, 4))[:, good] / counts[good]

    return np.sum(block(u) ** 2 * block(v) * weights, 1)


def lod_scanner(genotypes):
    """Additive+dominance LOD for standardized outcomes at every marker, as in run.py."""
    n, m = genotypes.shape
    x = genotypes.astype(float) - 1
    d = (genotypes == 1).astype(float)
    x -= x.mean(0)
    d -= d.mean(0)
    x /= np.linalg.norm(x, axis=0)
    d -= x * np.sum(x * d, axis=0)
    d /= np.linalg.norm(d, axis=0)
    q = np.ascontiguousarray(np.r_[x.T, d.T])

    def score(z):
        projection = q @ z
        r2 = projection[:m] ** 2 + projection[m:] ** 2
        return -.5 * n * np.log10(np.maximum(1 - r2, 1e-15))
    return score


def grid_offsets(rep, genotypes, u, v, mask, decomposition, mapping):
    acquisitions = [(w, r, c) for w in OFFSET_WIDTHS for r in range(w) for c in range(w)]
    y = np.array([offset_measurement(u, v, mask, *a) for a in acquisitions]).T
    d = decomposition[decomposition.population == rep]
    origin_error = max(np.max(abs(y[:, i] - d[d.block_width == w].coarse.to_numpy()))
                       for i, (w, r, c) in enumerate(acquisitions) if r == c == 0)
    assert origin_error < 1e-12, origin_error

    n = len(y)
    z = y - y.mean(0)
    z /= np.linalg.norm(z, axis=0)
    score = lod_scanner(genotypes)
    lod = score(z)
    rng = np.random.default_rng(2026101400 + rep)
    null = np.array([score(z[rng.permutation(n)]).max(0) for _ in range(PERMUTATIONS)])
    observed = lod[[MARKERS[l] for l in LOCI]]
    p = (1 + (null[:, None, :] >= observed[None]).sum(0)) / (PERMUTATIONS + 1)

    old = mapping[mapping.population == rep].set_index(['measurement', 'locus']).genome_only_p
    p_error = max(abs(p[i, j] - old[(f'block_{w}', l)])
                  for j, (w, r, c) in enumerate(acquisitions) if r == c == 0 for i, l in enumerate(LOCI))
    assert p_error == 0, p_error

    rows, ols_error = [], 0.
    for i, locus in enumerate(LOCI):
        x = design(genotypes[:, MARKERS[locus]])
        coef = np.linalg.lstsq(x, y, rcond=None)[0]
        fit = x @ coef
        direct = .5 * n * np.log10(((y - y.mean(0)) ** 2).sum(0) / ((y - fit) ** 2).sum(0))
        ols_error = max(ols_error, np.max(abs(direct - observed[i])))
        for j, (w, r, c) in enumerate(acquisitions):
            rows.append(dict(population=rep, block_width=w, offset_row=r, offset_col=c, locus=locus, lod=observed[i, j],
                             p=p[i, j], detected=p[i, j] <= .05, additive=coef[1, j], dominance=coef[2, j]))
    assert ols_error < 1e-7, ols_error
    return rows, dict(origin_measurement_error=float(origin_error), origin_genome_p_max_difference=float(p_error),
                      offset_OLS_LOD_error=float(ols_error))


def radial_spectrum(field, mask):
    """Radially averaged log10 power of the mean-subtracted disk field (bins of width 1/FFT_SIZE)."""
    a = np.zeros((FFT_SIZE, FFT_SIZE))
    a[:40, :40][mask] = field - field.mean()
    power = np.abs(np.fft.fft2(a)) ** 2
    f = np.fft.fftfreq(FFT_SIZE)
    radius = np.hypot(*np.meshgrid(f, f, indexing='ij'))
    bins = np.floor(radius * FFT_SIZE).astype(int).ravel()
    sums = np.bincount(bins, power.ravel())
    centres = (np.arange(len(sums)) + .5) / FFT_SIZE
    band = (centres >= BAND[0]) & (centres <= BAND[1])
    return centres[band], np.log10(sums[band] / np.bincount(bins)[band])


def prominence(p, i):
    left = i - 1
    while left >= 0 and p[left] <= p[i]:
        left -= 1
    right = i + 1
    while right < len(p) and p[right] <= p[i]:
        right += 1
    return p[i] - max(p[left + 1:i].min(), p[i + 1:right].min())


def spacing(field, mask):
    cv = field.std() / field.mean()
    result = dict(spatial_cv=cv, qualifying_peaks=0, frequency=np.nan, spacing=np.nan, prominence=np.nan)
    if cv < MIN_CV:
        return dict(result, pattern_class='patternless')
    f, p = radial_spectrum(field, mask)
    peaks = [i for i in range(1, len(p) - 1) if p[i] > p[i - 1] and p[i] > p[i + 1]]
    qualifying = sorted([i for i in peaks if prominence(p, i) >= MIN_PROMINENCE], key=lambda i: -p[i])
    result['qualifying_peaks'] = len(qualifying)
    if not qualifying or (len(qualifying) > 1 and p[qualifying[1]] - p[qualifying[0]] >= np.log10(COMPETING_RATIO)):
        return dict(result, pattern_class='ambiguous')
    i = qualifying[0]
    shift = .5 * (p[i - 1] - p[i + 1]) / (p[i - 1] - 2 * p[i] + p[i + 1])
    frequency = f[i] + shift / FFT_SIZE
    return dict(result, pattern_class='patterned', frequency=frequency, spacing=1 / frequency, prominence=prominence(p, i))


def one(rep, decomposition, mapping):
    ix, genotypes, u, v, mask = load(rep)
    coefficients = coefficient_decomposition(rep, ix, genotypes, decomposition)
    offsets, checks = grid_offsets(rep, genotypes, u, v, mask, decomposition, mapping)
    spacings = [dict(population=rep, individual_index=i, **{f'{l}_genotype': int(genotypes[j, MARKERS[l]]) for l in DECOMPOSITION_LOCI},
                     **spacing(u[j], mask)) for j, i in enumerate(ix)]
    checks = dict(population=rep, identity_max_residual=max(abs(r['identity_residual']) for r in coefficients), **checks)
    assert checks['identity_max_residual'] < 1e-10
    print('Completed', rep, flush=True)
    return coefficients, offsets, spacings, checks


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path('build/k-measurement-addendum'))
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    decomposition = pd.read_csv(EVIDENCE / 'decomposition.csv')
    mapping = pd.read_csv(EVIDENCE / 'mapping.csv')
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        results = list(ex.map(lambda rep: one(rep, decomposition, mapping), range(1, 21)))
    for i, name in enumerate(['coefficient_decomposition', 'grid_offset_mapping', 'spacing']):
        pd.DataFrame([row for r in results for row in r[i]]).to_csv(args.out / f'{name}.csv', index=False)
    (args.out / 'addendum_validation.json').write_text(json.dumps([r[3] for r in results], indent=2))
