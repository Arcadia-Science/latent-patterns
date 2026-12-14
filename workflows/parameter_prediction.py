"""Endpoint descriptors and population-held-out ridge prediction for Figure 8D."""
import csv

import numpy as np

WIDTHS = [1, 2, 4, 5, 8, 10, 20, 40]
PARAMS = ["a", "b", "k", "mu", "Du", "Dv"]
ALPHAS = np.array([0.0, 0.01, 0.1, 1.0, 10.0, 100.0])
FEATURE_NAMES = [
    "U_mean", "V_mean", "U_CV", "V_CV", "U_skew", "V_skew",
    "U_neighbor_corr", "V_neighbor_corr", "UV_corr",
    "U_fraction_above_mean", "V_fraction_above_mean",
    "mean_U2V", "cov_UV", "cov_U2_V",
]


def write_csv(path, rows, fields=None):
    rows = list(rows)
    if fields is None:
        fields = list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def rankdata(x):
    order = np.argsort(x, kind="stable")
    sx = x[order]
    starts = np.r_[0, np.flatnonzero(np.diff(sx)) + 1]
    ends = np.r_[starts[1:], len(x)]
    ranks = np.empty(len(x), float)
    ranks[order] = np.repeat((starts + ends - 1) / 2, ends - starts)
    return ranks


def block_fields(fields, mask, width):
    n = len(fields)
    side = 40 // width
    counts = mask.reshape(side, width, side, width).sum((1, 3))
    good = counts > 0
    full = np.zeros((n, 2, 40, 40), float)
    full[:, :, mask] = fields
    sums = full.reshape(n, 2, side, width, side, width).sum((3, 5))
    values = sums[:, :, good] / counts[good]
    weights = counts[good].astype(float) / counts.sum()
    coords = np.argwhere(good)
    lookup = {tuple(c): i for i, c in enumerate(coords)}
    pairs = []
    for i, (r, c) in enumerate(coords):
        for q in ((r + 1, c), (r, c + 1)):
            if q in lookup:
                pairs.append((i, lookup[q]))
    return values, weights, np.asarray(pairs, dtype=int).reshape(-1, 2)


def safe_divide(a, b):
    return np.divide(a, b, out=np.zeros_like(a, dtype=float), where=np.abs(b) > 1e-14)


def descriptors(fields, mask, width):
    z, w, pairs = block_fields(fields, mask, width)
    u, v = z[:, 0], z[:, 1]
    mu, mv = u @ w, v @ w
    cu, cv = u - mu[:, None], v - mv[:, None]
    vu, vv = (cu * cu) @ w, (cv * cv) @ w
    sdu, sdv = np.sqrt(vu), np.sqrt(vv)
    ucv, vcv = safe_divide(sdu, mu), safe_divide(sdv, mv)
    usk = safe_divide((cu ** 3) @ w, sdu ** 3)
    vsk = safe_divide((cv ** 3) @ w, sdv ** 3)
    if len(pairs):
        um = safe_divide(np.mean(cu[:, pairs[:, 0]] * cu[:, pairs[:, 1]], axis=1), vu)
        vm = safe_divide(np.mean(cv[:, pairs[:, 0]] * cv[:, pairs[:, 1]], axis=1), vv)
    else:
        um = vm = np.zeros(len(u))
    uv = safe_divide((cu * cv) @ w, sdu * sdv)
    ufa = (u > mu[:, None]) @ w
    vfa = (v > mv[:, None]) @ w
    moment = (u * u * v) @ w
    covuv = (u * v) @ w - mu * mv
    covu2v = moment - (u * u) @ w * mv
    out = np.c_[mu, mv, ucv, vcv, usk, vsk, um, vm, uv, ufa, vfa,
                moment, covuv, covu2v]
    assert out.shape[1] == len(FEATURE_NAMES) and np.isfinite(out).all()
    return out


def standardize(train, test):
    mean, sd = train.mean(0), train.std(0)
    keep = sd > 1e-10
    return (train[:, keep] - mean[keep]) / sd[keep], (test[:, keep] - mean[keep]) / sd[keep]


def ridge_predict(xtrain, ytrain, xtest, alpha):
    xs, xo = standardize(xtrain, xtest)
    ym, ys = ytrain.mean(0), ytrain.std(0)
    ys = np.where(ys > 1e-12, ys, 1.0)
    yz = (ytrain - ym) / ys
    gram = xs.T @ xs
    beta = np.linalg.solve(gram + (alpha + 1e-10) * np.eye(gram.shape[0]), xs.T @ yz)
    return (xo @ beta) * ys + ym


def choose_alpha(x, y, groups):
    unique = np.unique(groups)
    fold = {g: i % 5 for i, g in enumerate(unique)}
    scores = np.zeros(len(ALPHAS))
    for f in range(5):
        test = np.array([fold[g] == f for g in groups])
        for i, alpha in enumerate(ALPHAS):
            pred = ridge_predict(x[~test], y[~test], x[test], alpha)
            scale = y[~test].std(0)
            scores[i] += np.mean(((pred - y[test]) / scale) ** 2)
    return float(ALPHAS[np.argmin(scores)])


def outer_predictions(x, y, groups):
    pred = np.empty_like(y)
    selected = []
    for held in np.unique(groups):
        test = groups == held
        alpha = choose_alpha(x[~test], y[~test], groups[~test])
        pred[test] = ridge_predict(x[~test], y[~test], x[test], alpha)
        selected.append((int(held), alpha))
    return pred, selected


def metrics(y, pred, groups, width, model):
    rows = []
    for j, name in enumerate(PARAMS):
        residual = pred[:, j] - y[:, j]
        denom = np.sum((y[:, j] - y[:, j].mean()) ** 2)
        r2 = 1 - np.sum(residual ** 2) / denom
        rho = np.corrcoef(rankdata(y[:, j]), rankdata(pred[:, j]))[0, 1]
        sufficient = []
        for pop in np.unique(groups):
            take = groups == pop
            sufficient.append((take.sum(), y[take, j].sum(), np.sum(y[take, j] ** 2),
                               np.sum(residual[take] ** 2), residual[take].sum()))
        sufficient = np.asarray(sufficient)
        rng = np.random.default_rng(2026102700 + 100 * width + 10 * ["phenotype", "genotype", "combined"].index(model) + j)
        counts = np.apply_along_axis(np.bincount, 1, rng.integers(0, len(sufficient), (2000, len(sufficient))), minlength=len(sufficient))
        boot = counts @ sufficient
        total = boot[:, 0]
        boot_denom = boot[:, 2] - boot[:, 1] ** 2 / total
        boot_r2 = 1 - boot[:, 3] / boot_denom
        boot_rmse = np.sqrt(boot[:, 3] / total)
        r2_ci = np.quantile(boot_r2, [.025, .975])
        rmse_ci = np.quantile(boot_rmse, [.025, .975])
        rows.append(dict(width=width, model=model, parameter=name, r2=r2,
                         rmse=float(np.sqrt(np.mean(residual ** 2))),
                         bias=float(residual.mean()), spearman=float(rho),
                         r2_ci_low=float(r2_ci[0]), r2_ci_high=float(r2_ci[1]),
                         rmse_ci_low=float(rmse_ci[0]), rmse_ci_high=float(rmse_ci[1])))
    return rows
