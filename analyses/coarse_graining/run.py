"""Paired coarse-graining analysis for QTL and generating-parameter recovery."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

from pathlib import Path
import csv
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw/extended-panel-validation/populations"
EVIDENCE = ROOT / "evidence/coarse-graining"
FIGURES = ROOT / "figures/coarse-graining"
QTL_SOURCE = ROOT / "evidence/k-measurement-mechanism/recovery_summary.csv"
WIDTHS = [1, 2, 4, 5, 8, 10, 20, 40]
PARAMS = ["a", "b", "k", "mu", "Du", "Dv"]
QTL_LOCI = ["a", "b", "k", "mu", "Du", "Dv"]
MARKERS = [29, 239, 834, 964, 449, 659]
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


def architecture(y, pred, genotypes, groups, width, model):
    rows = []
    truth = []
    estimated = []
    for pop in np.unique(groups):
        take = groups == pop
        g = genotypes[take]
        design = np.c_[np.ones(take.sum()), g - 1, g == 1]
        truth.append(np.linalg.lstsq(design, y[take], rcond=None)[0][1:7])
        estimated.append(np.linalg.lstsq(design, pred[take], rcond=None)[0][1:7])
    truth, estimated = np.mean(truth, axis=0), np.mean(estimated, axis=0)
    for locus, i in zip(PARAMS, range(6)):
        for parameter, j in zip(PARAMS, range(6)):
            rows.append(dict(width=width, model=model, locus=locus, parameter=parameter,
                             diagonal=int(i == j), estimated_additive=estimated[i, j],
                             true_additive=truth[i, j]))
    diag = np.diag(estimated)
    off = estimated.copy(); np.fill_diagonal(off, 0)
    summary = dict(width=width, model=model,
                   diagonal_correlation=float(np.corrcoef(np.diag(truth), diag)[0, 1]),
                   off_diagonal_rms=float(np.sqrt(np.mean(off ** 2))),
                   diagonal_rms=float(np.sqrt(np.mean(diag ** 2))),
                   leakage_ratio=float(np.sqrt(np.mean(off ** 2)) / np.sqrt(np.mean(diag ** 2))))
    return rows, summary


def sensitivity_spectrum(x, y, width):
    xz = (x - x.mean(0)) / np.where(x.std(0) > 1e-10, x.std(0), 1)
    yz = (y - y.mean(0)) / y.std(0)
    beta = np.linalg.lstsq(yz, xz, rcond=None)[0]
    singular = np.linalg.svd(beta, compute_uv=False)
    relative = singular / singular[0]
    return [dict(width=width, component=i + 1, singular_value=s,
                 relative_singular_value=r) for i, (s, r) in enumerate(zip(singular, relative))]


def read_qtl():
    rows = []
    with QTL_SOURCE.open() as handle:
        for row in csv.DictReader(handle):
            if not row["measurement"].startswith("block_"):
                continue
            width = int(row["measurement"].split("_")[1])
            rows.append(dict(width=width, locus=row["locus"], recovered=int(row["recovered"]),
                             mean_lod=float(row["mean_lod"]), median_lod=float(row["median_lod"]),
                             rate=float(row["rate"]), ci_low=float(row["ci_low"]), ci_high=float(row["ci_high"])))
    return rows


def render(qtl, recovery, spectra, leakage):
    colors = dict(a="#999999", b="#7A5195", k="#EF5675", mu="#B0A8B9", Du="#2F80ED", Dv="#27AE60")
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.5))
    ax = axes[0, 0]
    for locus in QTL_LOCI:
        r = sorted([x for x in qtl if x["locus"] == locus], key=lambda z: z["width"])
        ax.plot([x["width"] for x in r], [x["recovered"] / 20 for x in r], "o-", label=locus, color=colors[locus])
    ax.set(xscale="log", xticks=WIDTHS, xticklabels=WIDTHS, ylim=(-.04, 1.04),
           xlabel="Block width (native pixels)", ylabel="Causal-locus recovery", title="A  QTL discovery rotates across loci")
    ax.legend(ncol=3, frameon=False, fontsize=8)
    ax = axes[0, 1]
    for p in PARAMS:
        r = sorted([x for x in recovery if x["model"] == "phenotype" and x["parameter"] == p], key=lambda z: z["width"])
        ax.plot([x["width"] for x in r], [x["r2"] for x in r], "o-", label=p, color=colors[p])
    ax.axhline(0, color="#888", lw=.8)
    ax.set(xscale="log", xticks=WIDTHS, xticklabels=WIDTHS, xlabel="Block width (native pixels)",
           ylabel="Held-out population R²", title="B  Parameter recovery from phenotype only")
    ax = axes[1, 0]
    for component in range(1, 7):
        r = sorted([x for x in spectra if x["component"] == component], key=lambda z: z["width"])
        ax.plot([x["width"] for x in r], [x["relative_singular_value"] for x in r], "o-", label=f"s{component}")
    ax.set(xscale="log", yscale="log", xticks=WIDTHS, xticklabels=WIDTHS,
           xlabel="Block width (native pixels)", ylabel="Relative singular value",
           title="C  Empirical parameter-to-measurement sensitivity")
    ax.legend(ncol=3, frameon=False, fontsize=8)
    ax = axes[1, 1]
    for model, label, style in [("phenotype", "Phenotype", "o-"), ("genotype", "Genotype", "s--"), ("combined", "Combined", "^-.")]:
        r = sorted([x for x in leakage if x["model"] == model], key=lambda z: z["width"])
        ax.plot([x["width"] for x in r], [x["leakage_ratio"] for x in r], style, label=label)
    ax.set(xscale="log", xticks=WIDTHS, xticklabels=WIDTHS, xlabel="Block width (native pixels)",
           ylabel="Off-diagonal / diagonal RMS effect", title="D  Parameter-attribution leakage")
    ax.legend(frameon=False)
    for ax in axes.ravel():
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(alpha=.15)
    fig.suptitle("Coarse-graining changes both genetic visibility and mechanistic attribution", fontsize=16)
    fig.text(.06, .015, "Same 20 populations (n=250 each). QTL: existing genome × 10-outcome permutation family. Parameter recovery: nested leave-one-population-out ridge.", fontsize=9)
    fig.tight_layout(rect=(0, .04, 1, .95))
    for ext in ("png", "pdf", "svg"):
        fig.savefig(FIGURES / f"coarse_graining.{ext}", dpi=180, bbox_inches="tight")
    plt.close(fig)


def main():
    EVIDENCE.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    fields, parameters, genotypes, groups = [], [], [], []
    mask = None
    native_error = 0.0
    mean_errors = []
    for pop in range(1, 21):
        with np.load(RAW / f"population_{pop:02}.npz") as z, \
             np.load(RAW / f"endpoint_fields_{pop:02}.npz") as f, \
             np.load(RAW / f"mapping_{pop:02}_n250.npz") as m:
            ix = m["selected_indices"]
            assert len(ix) == 250 and z["seed"] == f["seed"] == 2027100700 + pop
            if mask is None:
                mask = f["mask"].copy()
            else:
                assert np.array_equal(mask, f["mask"])
            selected_fields = f["fields"][ix].astype(float)
            fields.append(selected_fields)
            parameters.append(z["parameters"][ix])
            genotypes.append(z["genotypes"][ix][:, MARKERS])
            groups.extend([pop] * len(ix))
            native = np.mean(selected_fields[:, 0] ** 2 * selected_fields[:, 1], axis=1)
            native_error = max(native_error, float(np.max(np.abs(native - z["ideal"][ix, 0]))))
    fields = np.concatenate(fields)
    parameters = np.concatenate(parameters)
    genotypes = np.concatenate(genotypes)
    groups = np.asarray(groups)
    y = np.log(parameters)
    genotype_features = np.c_[genotypes - 1, genotypes == 1].astype(float)
    qtl = read_qtl()
    recovery_rows, alpha_rows, architecture_rows, leakage_rows, spectrum_rows = [], [], [], [], []
    feature_rows = []
    predictions = {}
    native_means = None
    for width in WIDTHS:
        x = descriptors(fields, mask, width)
        if native_means is None:
            native_means = x[:, :2].copy()
        mean_errors.append(float(np.max(np.abs(x[:, :2] - native_means))))
        for i, name in enumerate(FEATURE_NAMES):
            feature_rows.append(dict(width=width, feature=name, mean=float(x[:, i].mean()), sd=float(x[:, i].std())))
        spectrum_rows.extend(sensitivity_spectrum(x, y, width))
        for model, design in (("phenotype", x), ("genotype", genotype_features),
                              ("combined", np.c_[x, genotype_features])):
            pred, selected = outer_predictions(design, y, groups)
            predictions[(width, model)] = pred
            recovery_rows.extend(metrics(y, pred, groups, width, model))
            alpha_rows.extend(dict(width=width, model=model, held_out_population=p, alpha=a) for p, a in selected)
            arows, summary = architecture(y, pred, genotypes, groups, width, model)
            architecture_rows.extend(arows); leakage_rows.append(summary)
        print("completed width", width, flush=True)
    write_csv(EVIDENCE / "qtl_discovery.csv", qtl)
    write_csv(EVIDENCE / "parameter_recovery.csv", recovery_rows)
    write_csv(EVIDENCE / "selected_ridge_alpha.csv", alpha_rows)
    write_csv(EVIDENCE / "architecture_effects.csv", architecture_rows)
    write_csv(EVIDENCE / "architecture_leakage.csv", leakage_rows)
    write_csv(EVIDENCE / "sensitivity_spectrum.csv", spectrum_rows)
    write_csv(EVIDENCE / "feature_summary.csv", feature_rows)
    validation = dict(organisms=len(y), populations=len(np.unique(groups)), widths=WIDTHS,
                      native_U2V_max_abs_error=native_error,
                      maximum_weighted_mean_invariance_error=max(mean_errors),
                      finite_predictions=all(np.isfinite(v).all() for v in predictions.values()))
    (EVIDENCE / "validation.json").write_text(json.dumps(validation, indent=2) + "\n")
    assert native_error < 3e-6 and max(mean_errors) < 1e-12 and validation["finite_predictions"]
    render(qtl, recovery_rows, spectrum_rows, leakage_rows)
    primary = [r for r in recovery_rows if r["model"] == "phenotype"]
    lines = ["COARSE-GRAINING RESULTS", "", "Scope",
             "5,000 organisms in 20 existing populations; one architecture; endpoint fields only; no new development simulations.",
             "Parameter predictions are out-of-population and ridge tuning is nested within the training populations.", "", "QTL discovery"]
    for w in WIDTHS:
        hits = {r["locus"]: r["recovered"] for r in qtl if r["width"] == w}
        lines.append(f"width {w}: " + ", ".join(f"{p} {hits[p]}/20" for p in QTL_LOCI))
    lines += ["", "Phenotype-only parameter recovery (held-out R2)"]
    for w in WIDTHS:
        vals = {r["parameter"]: r["r2"] for r in primary if r["width"] == w}
        lines.append(f"width {w}: " + ", ".join(f"{p} {vals[p]:.3f}" for p in PARAMS))
    lines += ["", "Interpretation",
              "QTL recovery and numerical parameter recovery are different estimands. A locus can become more detectable as its parameter becomes no easier to infer from the endpoint panel.",
              "Off-diagonal architecture effects quantify parameter-attribution leakage, not false-positive QTLs.",
              "The endpoint panel can predict parameter-associated variation but cannot resolve the common kinetic time-scale symmetry; the sensitivity spectrum is descriptive rather than a structural identifiability proof.",
              "Cross-validation holds out populations from the same architecture. New-architecture transfer remains untested."]
    (EVIDENCE / "RESULTS.txt").write_text("\n".join(lines) + "\n")
    print(json.dumps(validation, indent=2))


if __name__ == "__main__":
    main()
