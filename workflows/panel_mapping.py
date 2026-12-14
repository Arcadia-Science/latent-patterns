"""Genome-wide joint regression using a separate SVD for each distinct panel."""
import time

import numpy as np

from .common import marker_basis

RANK_RTOL = 1e-8


def standardized(y):
    if not np.isfinite(y).all():
        raise ValueError("Missing panel measurements")
    centered = y - y.mean(axis=0)
    sd = centered.std(axis=0)
    variable = sd >= 1e-10
    centered[:, ~variable] = 0
    centered[:, variable] /= sd[variable]
    return centered


def panel_basis(x):
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    return u[:, s > s[0] * RANK_RTOL]


def mapping(G, Y, orders, sizes, permutations, seed):
    start = time.perf_counter()
    n, markers = G.shape
    W = standardized(Y)
    # Represent each local SVD in common sample coordinates. Keep *all*
    # coordinates here: only the individual panel SVD determines its rank.
    U, _, _ = np.linalg.svd(W, full_matrices=False)
    panels = {}
    lookup = np.empty((len(orders), len(sizes)), dtype=int)
    for i, order in enumerate(orders):
        for j, size in enumerate(sizes):
            key = tuple(sorted(order[:size]))
            lookup[i, j] = panels.setdefault(key, len(panels))

    # A marker has two orthonormal predictors. Its 2 x 2 fitted covariance
    # depends only on the phenotype projector, which permutations preserve.
    tri = np.triu_indices(U.shape[1])
    offdiag = tri[0] != tri[1]
    projectors = np.empty((len(panels), len(tri[0])))
    ranks = []
    for key, idx in panels.items():
        z = panel_basis(W[:, key])
        coords = U.T @ z
        np.testing.assert_allclose(coords.T @ coords, np.eye(z.shape[1]), atol=1e-12)
        projectors[idx] = (coords @ coords.T)[tri]
        ranks.append(z.shape[1])
    projectors[:, offdiag] *= 2
    Q = marker_basis(G)
    if not np.isfinite(Q).all():
        raise ValueError("Marker without estimable genotype effects")

    def score(order):
        a, d = np.split(Q @ U[order], 2)
        i, j = tri
        products = np.concatenate([a[:, i] * a[:, j], d[:, i] * d[:, j],
                                   (a[:, i] * d[:, j] + a[:, j] * d[:, i]) / 2])
        aa, dd, ad = np.split(products @ projectors.T, 3)
        det = np.maximum((1 - aa) * (1 - dd) - ad**2, 1e-15)
        return -0.5 * n * np.log10(det)

    def direct_check(order, scores):
        errors = []
        for chain in [0, len(orders)//2, len(orders)-1]:
            for j, size in enumerate(sizes):
                z = panel_basis(W[order][:, orders[chain, :size]])
                for m in [0, markers//2, markers-1]:
                    X = np.column_stack([np.ones(n), G[:, m], G[:, m] == 1])
                    e = z - X @ np.linalg.lstsq(X, z, rcond=None)[0]
                    direct = -0.5 * n * np.linalg.slogdet(e.T @ e)[1] / np.log(10)
                    errors.append(abs(scores[m, lookup[chain, j]] - direct))
        error = float(max(errors))
        if error > 1e-6:
            raise ValueError(f"Direct regression LOD discrepancy: {error}")
        return error

    order = np.arange(n)
    observed = score(order)
    checks = dict(rank_rtol=RANK_RTOL, distinct_panels=len(panels),
                  full_rank=int(ranks[lookup[0, -1]]),
                  direct_regression_max_error=direct_check(order, observed))
    null = np.empty((permutations, len(orders), len(sizes)))
    rng = np.random.default_rng(seed)
    for b in range(permutations):
        order = rng.permutation(n)
        scores = score(order)
        if b == 0:
            checks['first_permutation_direct_regression_max_error'] = direct_check(order, scores)
        null[b] = scores.max(axis=0)[lookup]
    checks['seconds'] = time.perf_counter() - start
    return observed[:, lookup], null, np.asarray(ranks)[lookup], checks
