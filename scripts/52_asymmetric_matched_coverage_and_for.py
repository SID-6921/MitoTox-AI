"""Kolliputi item SEVEN: preliminary symmetric-vs-cost-weighted comparison,
matched on BOTH coverage and retained false-omission risk, full 1,091-
chemical locked test set, shipped classification threshold 0.382.
"""
import numpy as np
import pandas as pd

THRESHOLD = 0.382
MARGIN_CUTOFF = 0.082
COST_RATIO = (1 - THRESHOLD) / THRESHOLD


def symmetric_fixed_band(y, p, cutoff=MARGIN_CUTOFF, thresh=THRESHOLD):
    margin = np.abs(p - 0.5)
    retain = margin > cutoff
    y_k, p_k = y[retain], p[retain]
    neg = p_k < thresh
    FOR = y_k[neg].mean() if neg.sum() > 0 else np.nan
    return retain.mean(), FOR, int(neg.sum())


def asymmetric_cost_band_at_coverage(y, p, target_coverage, thresh=THRESHOLD):
    """Refer the highest-expected-cost chemicals first, until target coverage is hit."""
    cost = np.where(p < thresh, p * COST_RATIO, (1 - p) * 1.0)
    order = np.argsort(cost)  # ascending cost: lowest-cost (safest) first = retained
    n_keep = int(round(len(y) * target_coverage))
    keep = order[:n_keep]  # head = lowest cost = safest = retained
    y_k, p_k = y[keep], p[keep]
    neg = p_k < thresh
    FOR = y_k[neg].mean() if neg.sum() > 0 else np.nan
    return FOR, int(neg.sum())


def asymmetric_cost_band_at_for(y, p, target_for, thresh=THRESHOLD, tol=0.0005):
    """Binary-search the asymmetric band's coverage to match a target retained FOR."""
    cost = np.where(p < thresh, p * COST_RATIO, (1 - p) * 1.0)
    order = np.argsort(cost)
    lo, hi = 1, len(y)
    best = None
    for n_keep in range(lo, hi + 1):
        keep = order[:n_keep]
        y_k, p_k = y[keep], p[keep]
        neg = p_k < thresh
        if neg.sum() == 0:
            continue
        FOR = y_k[neg].mean()
        if best is None or abs(FOR - target_for) < abs(best[1] - target_for):
            best = (n_keep / len(y), FOR, int(neg.sum()))
        if abs(FOR - target_for) < tol:
            return n_keep / len(y), FOR, int(neg.sum())
    return best


def main():
    scores = pd.read_csv("data/processed/step2_uncertainty_baseline_scores.csv")
    y = scores.label.values
    p = scores.predicted_proba.values
    n = len(y)

    cov_sym, for_sym, nneg_sym = symmetric_fixed_band(y, p)
    print(f"Symmetric fixed band (shipped, |p-0.5|<=0.082): coverage={cov_sym:.4f}, "
          f"retained FOR={for_sym:.4f} (n_neg={nneg_sym})")

    print("\n--- Matched on COVERAGE: asymmetric band at the same realized coverage ---")
    for_asym_cov, nneg_asym_cov = asymmetric_cost_band_at_coverage(y, p, cov_sym)
    print(f"Asymmetric, coverage={cov_sym:.4f} (matched): retained FOR={for_asym_cov:.4f} "
          f"(n_neg={nneg_asym_cov})")
    print(f"Delta FOR (asymmetric - symmetric) at matched coverage: {for_asym_cov - for_sym:+.4f}")

    print("\n--- Matched on FOR: asymmetric band's coverage at the same retained FOR ---")
    cov_asym_for, for_check, nneg_asym_for = asymmetric_cost_band_at_for(y, p, for_sym)
    print(f"Asymmetric, FOR={for_check:.4f} (matched to symmetric's {for_sym:.4f}): "
          f"coverage={cov_asym_for:.4f} (n_neg={nneg_asym_for})")
    print(f"Delta coverage (asymmetric - symmetric) at matched FOR: {cov_asym_for - cov_sym:+.4f}")

    print("\nBootstrap CI on the FOR difference at matched coverage (5000 draws):")
    rng = np.random.default_rng(0)
    diffs = []
    for _ in range(5000):
        idx = rng.integers(0, n, n)
        yb, pb = y[idx], p[idx]
        _, fsym_b, _ = symmetric_fixed_band(yb, pb)
        fasym_b, _ = asymmetric_cost_band_at_coverage(yb, pb, cov_sym)
        if not (np.isnan(fsym_b) or np.isnan(fasym_b)):
            diffs.append(fasym_b - fsym_b)
    diffs = np.array(diffs)
    print(f"mean={diffs.mean():.4f}, 95% CI [{np.percentile(diffs,2.5):.4f}, {np.percentile(diffs,97.5):.4f}], "
          f"n_valid={len(diffs)}")


if __name__ == "__main__":
    main()
