"""Kolliputi follow-up (2026-12-23, 9:54pm reply): operating-point table.

AURC averages across the whole 0-100% coverage range, but the product
operates around 80% coverage (milestone refers <=20%). This computes the
actual decision-relevant comparison: all six methods at 80/75/70% coverage,
reporting selective AUROC, selective error, selective precision, and
retained prevalence side by side (prevalence shift can inflate AUROC without
meaning anything for the product), plus pairwise bootstrap 95% CIs (2,000
resamples, seed 42) comparing threshold_distance (the adopted primary
probability-based referral signal, rank-identical to model_disagreement)
against each of the other methods at each coverage point.
"""
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score, precision_score

SEED = 42
RNG = np.random.default_rng(SEED)
N_BOOT = 2000
THRESHOLD = 0.5
COVERAGE_GRID = [80, 75, 70]
PRIMARY = "threshold_distance"
OTHERS = ["model_disagreement", "max_tanimoto_similarity", "mean_5nn_distance", "conformal_nonconformity", "random"]
METHODS = [PRIMARY] + OTHERS

SCORES_PATH = "data/processed/step2_uncertainty_baseline_scores.csv"
TABLE_OUT = "data/processed/step2_operating_point_table.csv"
MARGIN_OUT = "data/processed/step2_operating_point_margins.csv"


def retained_stats(y, p, uncertainty, coverage_pct):
    n = len(y)
    order = np.argsort(-uncertainty)
    n_refer = int(round(n * (100 - coverage_pct) / 100))
    keep_idx = order[n_refer:]
    y_sub, p_sub = y[keep_idx], p[keep_idx]
    y_pred_sub = (p_sub >= THRESHOLD).astype(int)
    error_rate = (y_pred_sub != y_sub).mean()
    prevalence = y_sub.mean()
    auroc = roc_auc_score(y_sub, p_sub) if len(set(y_sub)) > 1 else np.nan
    auprc = average_precision_score(y_sub, p_sub) if len(set(y_sub)) > 1 else np.nan
    precision = precision_score(y_sub, y_pred_sub, zero_division=0)
    return {
        "n_retained": len(keep_idx), "prevalence": prevalence, "error_rate": error_rate,
        "precision": precision, "auroc": auroc, "auprc": auprc,
    }


def main():
    scores = pd.read_csv(SCORES_PATH, low_memory=False)
    y = scores["label"].values
    p = scores["predicted_proba"].values

    rows = []
    for method in METHODS:
        unc = scores[method].values
        for cov in COVERAGE_GRID:
            stats = retained_stats(y, p, unc, cov)
            rows.append({"method": method, "coverage_pct": cov, **stats})
    table = pd.DataFrame(rows)
    table.to_csv(TABLE_OUT, index=False)
    print(table.to_string(index=False))

    margin_rows = []
    n = len(y)
    for other in OTHERS:
        for cov in COVERAGE_GRID:
            boot_err_diff, boot_auroc_diff = [], []
            for _ in range(N_BOOT):
                idx = RNG.integers(0, n, size=n)
                yb, pb = y[idx], p[idx]
                primary_stats = retained_stats(yb, pb, scores[PRIMARY].values[idx], cov)
                other_stats = retained_stats(yb, pb, scores[other].values[idx], cov)
                boot_err_diff.append(primary_stats["error_rate"] - other_stats["error_rate"])
                if not (np.isnan(primary_stats["auroc"]) or np.isnan(other_stats["auroc"])):
                    boot_auroc_diff.append(primary_stats["auroc"] - other_stats["auroc"])
            point_primary = table[(table.method == PRIMARY) & (table.coverage_pct == cov)].iloc[0]
            point_other = table[(table.method == other) & (table.coverage_pct == cov)].iloc[0]
            err_ci = (np.percentile(boot_err_diff, 2.5), np.percentile(boot_err_diff, 97.5))
            auroc_ci = (np.percentile(boot_auroc_diff, 2.5), np.percentile(boot_auroc_diff, 97.5)) if boot_auroc_diff else (np.nan, np.nan)
            margin_rows.append({
                "comparison": PRIMARY + " minus " + other, "coverage_pct": cov,
                "error_rate_diff": point_primary.error_rate - point_other.error_rate,
                "error_rate_CI95_low": err_ci[0], "error_rate_CI95_high": err_ci[1],
                "auroc_diff": point_primary.auroc - point_other.auroc,
                "auroc_CI95_low": auroc_ci[0], "auroc_CI95_high": auroc_ci[1],
            })
    margins = pd.DataFrame(margin_rows)
    margins.to_csv(MARGIN_OUT, index=False)
    print()
    print(margins.to_string(index=False))

    print("\nACCEPTANCE (probability-based referral beats random and similarity methods, "
          "error_rate diff CI excludes 0, negative = primary better):")
    for _, r in margins.iterrows():
        if "random" in r.comparison or "similarity" in r.comparison or "5nn" in r.comparison:
            beats = r.error_rate_CI95_high < 0
            print(f"  {r.comparison} @ {r.coverage_pct}%: diff={r.error_rate_diff:.4f} "
                  f"CI=({r.error_rate_CI95_low:.4f}, {r.error_rate_CI95_high:.4f}) -> {'YES' if beats else 'NO'}")


if __name__ == "__main__":
    main()
