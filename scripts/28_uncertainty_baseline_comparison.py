"""Priority 1, item 2 (Kolliputi, 2026-12-23): uncertainty baseline comparison.

Compares six referral/triage methods against the locked scaffold Random
Forest test-set predictions (same model, same test set as scripts/09-12):

  1. model_disagreement      - std of predicted probability across the
                                forest's 500 trees (the method already used
                                in scripts/12 and in the Aims-page claim).
  2. threshold_distance      - |p - 0.5|; the simplest possible confidence
                                proxy.
  3. max_tanimoto_similarity - max ECFP4 Tanimoto similarity to the nearest
                                scaffold-train compound (the complement of
                                the "AD novelty" measure already computed in
                                scripts/12).
  4. mean_5nn_distance       - mean Tanimoto distance to the 5 nearest
                                scaffold-train compounds (less single-point-
                                sensitive applicability-domain measure).
  5. conformal_nonconformity - inductive conformal prediction, LAC
                                nonconformity, class-conditional (Mondrian)
                                calibration pools built on the already-
                                existing scaffold-val fold; 1 - credibility
                                is used as the referral score.
  6. random                  - fixed-seed random ordering, the floor every
                                other method has to beat.

For each method, "refer" means rank test chemicals by that method's
uncertainty score (descending, most uncertain first) and remove the top
0/10/20/30/40% before scoring what remains (coverage = 100/90/80/70/60%).

Deliverables: risk-coverage curves (error rate and selective AUROC/AUPRC vs
coverage) for all six methods on one table, area under the risk-coverage
(error-rate) curve per method, and case-level bootstrap 95% CIs (2,000
resamples, seed 42) on the margin between model_disagreement and each of
threshold_distance / max_tanimoto_similarity, both on AURC and on the error
rate at the 80% coverage operating point already established as the
project's reference point (scripts/12).

Acceptance: model_disagreement must beat threshold_distance and
max_tanimoto_similarity by a margin whose bootstrap CI excludes 0.
"""
import numpy as np
import pandas as pd
import joblib
from sklearn.metrics import roc_auc_score, average_precision_score

SEED = 42
RNG = np.random.default_rng(SEED)
N_BOOT = 2000

DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
MODEL_PATH = "models/scaffold_random_forest.joblib"
CURVES_OUT = "data/processed/step2_uncertainty_baseline_curves.csv"
MARGIN_OUT = "data/processed/step2_uncertainty_baseline_margins.csv"
SCORES_OUT = "data/processed/step2_uncertainty_baseline_scores.csv"
PLOT_OUT = "results/figures/risk_coverage_six_methods.png"

FP_COLS = [f"ecfp4_{i}" for i in range(2048)]
DESCRIPTOR_COLS = [
    "mol_weight", "logp", "tpsa", "hbd", "hba",
    "rotatable_bonds", "aromatic_rings", "heavy_atoms", "fraction_csp3",
]
FEATURE_COLS = FP_COLS + DESCRIPTOR_COLS
THRESHOLD = 0.5
COVERAGE_GRID = [100, 90, 80, 70, 60]
REFERENCE_COVERAGE = 80

METHODS = [
    "model_disagreement", "threshold_distance", "max_tanimoto_similarity",
    "mean_5nn_distance", "conformal_nonconformity", "random",
]


def tanimoto_matrix(query_bits, ref_bits):
    intersection = query_bits @ ref_bits.T
    query_pop = query_bits.sum(axis=1, keepdims=True)
    ref_pop = ref_bits.sum(axis=1, keepdims=True).T
    union = query_pop + ref_pop - intersection
    return np.divide(intersection, union, out=np.zeros_like(intersection, dtype=float), where=union > 0)


def mean_knn_distance(sim_matrix, k=5):
    topk = np.sort(sim_matrix, axis=1)[:, -k:]
    return 1 - topk.mean(axis=1)


def conformal_nonconformity(p_val, y_val, p_test):
    """Inductive conformal prediction, LAC nonconformity (alpha = 1 - p_hat(y)),
    class-conditional (Mondrian) calibration pools from the val fold.
    Returns 1 - credibility for each test point (higher = more nonconforming)."""
    alpha_calib = np.where(y_val == 1, 1 - p_val, p_val)
    pool1 = np.sort(alpha_calib[y_val == 1])
    pool0 = np.sort(alpha_calib[y_val == 0])

    def pvalue(pool, alpha_test):
        n = len(pool)
        idx = np.searchsorted(pool, alpha_test, side="left")
        n_ge = n - idx
        return (n_ge + 1) / (n + 1)

    alpha_test_1 = 1 - p_test
    alpha_test_0 = p_test
    p1 = pvalue(pool1, alpha_test_1)
    p0 = pvalue(pool0, alpha_test_0)
    credibility = np.maximum(p1, p0)
    return 1 - credibility


def compute_all_scores(df, model):
    train = df[df["scaffold_split"] == "train"]
    val = df[df["scaffold_split"] == "val"]
    test = df[df["scaffold_split"] == "test"]

    X_test = test[FEATURE_COLS].values
    X_val = val[FEATURE_COLS].values
    y_test = test["label"].values
    y_val = val["label"].values

    tree_probs_test = np.stack([tree.predict_proba(X_test)[:, 1] for tree in model.estimators_])
    p_test = tree_probs_test.mean(axis=0)
    p_val = model.predict_proba(X_val)[:, 1]

    disagreement = tree_probs_test.std(axis=0)
    threshold_distance_unc = -np.abs(p_test - 0.5)

    train_fp = train[FP_COLS].values.astype(float)
    test_fp = test[FP_COLS].values.astype(float)
    sim_matrix = tanimoto_matrix(test_fp, train_fp)
    max_similarity_unc = -sim_matrix.max(axis=1)
    mean5nn_dist = mean_knn_distance(sim_matrix, k=5)

    conformal_unc = conformal_nonconformity(p_val, y_val, p_test)
    random_unc = RNG.permutation(len(test)).astype(float)

    scores = pd.DataFrame({
        "DTXSID": test["DTXSID"].values,
        "label": y_test,
        "predicted_proba": p_test,
        "model_disagreement": disagreement,
        "threshold_distance": threshold_distance_unc,
        "max_tanimoto_similarity": max_similarity_unc,
        "mean_5nn_distance": mean5nn_dist,
        "conformal_nonconformity": conformal_unc,
        "random": random_unc,
    })
    return scores


def risk_coverage_row(y, p, uncertainty, coverage_pct):
    n = len(y)
    order = np.argsort(-uncertainty)
    n_refer = int(round(n * (100 - coverage_pct) / 100))
    keep_idx = order[n_refer:]
    y_sub, p_sub = y[keep_idx], p[keep_idx]
    y_pred_sub = (p_sub >= THRESHOLD).astype(int)
    err = (y_pred_sub != y_sub).mean()
    auroc = roc_auc_score(y_sub, p_sub) if len(set(y_sub)) > 1 else np.nan
    auprc = average_precision_score(y_sub, p_sub) if len(set(y_sub)) > 1 else np.nan
    return err, auroc, auprc, len(keep_idx)


def aurc_error(coverages, errors):
    order = np.argsort(coverages)
    c = np.array(coverages, dtype=float)[order]
    e = np.array(errors, dtype=float)[order]
    area = np.sum((c[1:] - c[:-1]) * (e[1:] + e[:-1]) / 2.0)
    return area / (c.max() - c.min())


def main():
    df = pd.read_csv(DATASET_PATH, low_memory=False).merge(
        pd.read_csv(SPLITS_PATH, low_memory=False), on="DTXSID", how="inner"
    )
    model = joblib.load(MODEL_PATH)
    scores = compute_all_scores(df, model)
    scores.to_csv(SCORES_OUT, index=False)

    y = scores["label"].values
    p = scores["predicted_proba"].values

    curve_rows = []
    point_ref_err = {}
    for method in METHODS:
        unc = scores[method].values
        for cov in COVERAGE_GRID:
            err, auroc, auprc, n_keep = risk_coverage_row(y, p, unc, cov)
            curve_rows.append({
                "method": method, "coverage_pct": cov, "n_retained": n_keep,
                "error_rate": err, "auroc": auroc, "auprc": auprc,
            })
            if cov == REFERENCE_COVERAGE:
                point_ref_err[method] = err
    curves = pd.DataFrame(curve_rows)

    aurc_rows = []
    for method in METHODS:
        sub = curves[curves.method == method]
        aurc_rows.append({"method": method, "aurc_error": aurc_error(sub.coverage_pct.values, sub.error_rate.values)})
    aurc_df = pd.DataFrame(aurc_rows).set_index("method")
    curves = curves.merge(aurc_df.reset_index(), on="method", how="left")
    curves.to_csv(CURVES_OUT, index=False)
    print(curves.to_string(index=False))
    print()
    print(aurc_df.sort_values("aurc_error").to_string())

    n = len(y)
    boot_aurc = {m: [] for m in METHODS}
    boot_ref_err = {m: [] for m in METHODS}
    for b in range(N_BOOT):
        idx = RNG.integers(0, n, size=n)
        yb, pb = y[idx], p[idx]
        for method in METHODS:
            uncb = scores[method].values[idx]
            errs, covs = [], []
            for cov in COVERAGE_GRID:
                err, _, _, _ = risk_coverage_row(yb, pb, uncb, cov)
                errs.append(err)
                covs.append(cov)
                if cov == REFERENCE_COVERAGE:
                    boot_ref_err[method].append(err)
            boot_aurc[method].append(aurc_error(covs, errs))

    margin_rows = []
    for other in ["threshold_distance", "max_tanimoto_similarity"]:
        d_aurc = np.array(boot_aurc["model_disagreement"]) - np.array(boot_aurc[other])
        d_err = np.array(boot_ref_err["model_disagreement"]) - np.array(boot_ref_err[other])
        margin_rows.append({
            "comparison": "model_disagreement minus " + other,
            "metric": "AURC (lower is better; disagreement should be more negative)",
            "point_estimate": aurc_df.loc["model_disagreement", "aurc_error"] - aurc_df.loc[other, "aurc_error"],
            "CI95_low": np.percentile(d_aurc, 2.5), "CI95_high": np.percentile(d_aurc, 97.5),
        })
        margin_rows.append({
            "comparison": "model_disagreement minus " + other,
            "metric": "error_rate at " + str(REFERENCE_COVERAGE) + "% coverage",
            "point_estimate": point_ref_err["model_disagreement"] - point_ref_err[other],
            "CI95_low": np.percentile(d_err, 2.5), "CI95_high": np.percentile(d_err, 97.5),
        })
    margin_df = pd.DataFrame(margin_rows)
    margin_df.to_csv(MARGIN_OUT, index=False)
    print()
    print(margin_df.to_string(index=False))

    print()
    for other in ["threshold_distance", "max_tanimoto_similarity"]:
        sub = margin_df[margin_df.comparison == "model_disagreement minus " + other]
        aurc_row = sub[sub.metric.str.startswith("AURC")].iloc[0]
        beats = aurc_row.CI95_high < 0
        verdict = "YES" if beats else "NO"
        print("ACCEPTANCE: disagreement beats " + other + " on AURC, margin outside CI? "
              + "CI=(" + format(aurc_row.CI95_low, ".4f") + ", " + format(aurc_row.CI95_high, ".4f") + ") -> " + verdict)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 6))
    for method in METHODS:
        sub = curves[curves.method == method].sort_values("coverage_pct")
        ax.plot(sub.coverage_pct, sub.error_rate, marker="o", label=method)
    ax.set_xlabel("Coverage retained (%)")
    ax.set_ylabel("Error rate on retained chemicals")
    ax.set_title("Risk-coverage curves: six referral methods")
    ax.invert_xaxis()
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(PLOT_OUT, dpi=150)
    print("wrote " + PLOT_OUT + ", " + CURVES_OUT + ", " + MARGIN_OUT + ", " + SCORES_OUT)


if __name__ == "__main__":
    main()
