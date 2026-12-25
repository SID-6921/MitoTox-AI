"""Kolliputi follow-up (2026-12-24, evening): the six-method uncertainty
benchmark (scripts/28) and the operating-point margin table (scripts/30)
were both computed at classification threshold 0.5. The shipped threshold
is 0.382. AUROC/AUPRC are threshold-free and unaffected; error-rate-derived
quantities (AURC, operating-point error, all margins) are not, and are
recomputed here using the already-computed uncertainty scores (ranking
itself does not depend on classification threshold) with y_pred re-derived
at 0.382.
"""
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score, precision_score

SEED = 42
RNG = np.random.default_rng(SEED)
N_BOOT = 2000

SCORES_PATH = "data/processed/step2_uncertainty_baseline_scores.csv"
CURVES_OUT = "data/processed/step2_uncertainty_baseline_curves_0382.csv"
MARGIN_OUT = "data/processed/step2_uncertainty_baseline_margins_0382.csv"
OPTABLE_OUT = "data/processed/step2_operating_point_table_0382.csv"
OPMARGIN_OUT = "data/processed/step2_operating_point_margins_0382.csv"

THRESHOLD = 0.382
COVERAGE_GRID = [100, 90, 80, 70, 60]
REFERENCE_COVERAGE = 80
OPTABLE_COVERAGE_GRID = [80, 75, 70]
PRIMARY = "threshold_distance"
METHODS = [
    "model_disagreement", "threshold_distance", "max_tanimoto_similarity",
    "mean_5nn_distance", "conformal_nonconformity", "random",
]
OTHERS = [m for m in METHODS if m != PRIMARY]


def risk_coverage_row(y, p, uncertainty, coverage_pct, threshold=THRESHOLD):
    n = len(y)
    order = np.argsort(-uncertainty)
    n_refer = int(round(n * (100 - coverage_pct) / 100))
    keep_idx = order[n_refer:]
    y_sub, p_sub = y[keep_idx], p[keep_idx]
    y_pred_sub = (p_sub >= threshold).astype(int)
    err = (y_pred_sub != y_sub).mean()
    auroc = roc_auc_score(y_sub, p_sub) if len(set(y_sub)) > 1 else np.nan
    auprc = average_precision_score(y_sub, p_sub) if len(set(y_sub)) > 1 else np.nan
    precision = precision_score(y_sub, y_pred_sub, zero_division=0)
    prevalence = y_sub.mean()
    return err, auroc, auprc, precision, prevalence, len(keep_idx)


def aurc_error(coverages, errors):
    order = np.argsort(coverages)
    c = np.array(coverages, dtype=float)[order]
    e = np.array(errors, dtype=float)[order]
    area = np.sum((c[1:] - c[:-1]) * (e[1:] + e[:-1]) / 2.0)
    return area / (c.max() - c.min())


def main():
    scores = pd.read_csv(SCORES_PATH, low_memory=False)
    y = scores["label"].values
    p = scores["predicted_proba"].values
    n = len(y)

    # ---------- Part A: AURC benchmark (scripts/28 equivalent) at 0.382 ----------
    curve_rows = []
    point_ref_err = {}
    for method in METHODS:
        unc = scores[method].values
        for cov in COVERAGE_GRID:
            err, auroc, auprc, _, _, n_keep = risk_coverage_row(y, p, unc, cov)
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
    print("=== AURC (error), classification threshold = 0.382 ===")
    print(aurc_df.sort_values("aurc_error").to_string())
    print()
    print("=== error rate at 80% coverage (reference operating point), threshold = 0.382 ===")
    for m, e in sorted(point_ref_err.items(), key=lambda x: x[1]):
        print(f"  {m}: {100*e:.2f}%")

    boot_aurc = {m: [] for m in METHODS}
    boot_ref_err = {m: [] for m in METHODS}
    for b in range(N_BOOT):
        idx = RNG.integers(0, n, size=n)
        yb, pb = y[idx], p[idx]
        for method in METHODS:
            uncb = scores[method].values[idx]
            errs, covs = [], []
            for cov in COVERAGE_GRID:
                err, _, _, _, _, _ = risk_coverage_row(yb, pb, uncb, cov)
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
            "comparison": "model_disagreement minus " + other, "metric": "AURC",
            "point_estimate": aurc_df.loc["model_disagreement", "aurc_error"] - aurc_df.loc[other, "aurc_error"],
            "CI95_low": np.percentile(d_aurc, 2.5), "CI95_high": np.percentile(d_aurc, 97.5),
        })
        margin_rows.append({
            "comparison": "model_disagreement minus " + other,
            "metric": f"error_rate at {REFERENCE_COVERAGE}% coverage",
            "point_estimate": point_ref_err["model_disagreement"] - point_ref_err[other],
            "CI95_low": np.percentile(d_err, 2.5), "CI95_high": np.percentile(d_err, 97.5),
        })
    margin_df = pd.DataFrame(margin_rows)
    margin_df.to_csv(MARGIN_OUT, index=False)
    print()
    print("=== bootstrap margins (threshold = 0.382) ===")
    print(margin_df.to_string(index=False))

    # ---------- Part B: operating-point table (scripts/30 equivalent) at 0.382 ----------
    op_rows = []
    for method in METHODS:
        unc = scores[method].values
        for cov in OPTABLE_COVERAGE_GRID:
            err, auroc, auprc, precision, prevalence, n_keep = risk_coverage_row(y, p, unc, cov)
            op_rows.append({
                "method": method, "coverage_pct": cov, "n_retained": n_keep,
                "prevalence": prevalence, "error_rate": err, "precision": precision,
                "auroc": auroc, "auprc": auprc,
            })
    op_table = pd.DataFrame(op_rows)
    op_table.to_csv(OPTABLE_OUT, index=False)
    print()
    print("=== operating-point table, threshold = 0.382 ===")
    print(op_table.to_string(index=False))

    opmargin_rows = []
    for other in OTHERS:
        for cov in OPTABLE_COVERAGE_GRID:
            boot_err_diff = []
            for _ in range(N_BOOT):
                idx = RNG.integers(0, n, size=n)
                yb, pb = y[idx], p[idx]
                primary_err, _, _, _, _, _ = risk_coverage_row(yb, pb, scores[PRIMARY].values[idx], cov)
                other_err, _, _, _, _, _ = risk_coverage_row(yb, pb, scores[other].values[idx], cov)
                boot_err_diff.append(primary_err - other_err)
            point_primary = op_table[(op_table.method == PRIMARY) & (op_table.coverage_pct == cov)].iloc[0]
            point_other = op_table[(op_table.method == other) & (op_table.coverage_pct == cov)].iloc[0]
            err_ci = (np.percentile(boot_err_diff, 2.5), np.percentile(boot_err_diff, 97.5))
            opmargin_rows.append({
                "comparison": PRIMARY + " minus " + other, "coverage_pct": cov,
                "error_rate_diff_points": 100 * (point_primary.error_rate - point_other.error_rate),
                "CI95_low_points": 100 * err_ci[0], "CI95_high_points": 100 * err_ci[1],
            })
    opmargin_df = pd.DataFrame(opmargin_rows)
    opmargin_df.to_csv(OPMARGIN_OUT, index=False)
    print()
    print("=== operating-point margins (threshold_distance vs each other method), threshold = 0.382 ===")
    print(opmargin_df.to_string(index=False))
    print()
    print("ACCEPTANCE (negative diff = threshold_distance better, CI must exclude 0):")
    for _, r in opmargin_df.iterrows():
        beats = r.CI95_high_points < 0
        print(f"  {r.comparison} @ {r.coverage_pct}%: diff={r.error_rate_diff_points:.2f}pts "
              f"CI=({r.CI95_low_points:.2f}, {r.CI95_high_points:.2f}) -> {'YES' if beats else 'NO'}")


if __name__ == "__main__":
    main()
