"""Block B (Kolliputi, 2026-12-23): Mondrian class-conditional inductive
conformal prediction, plus the margin-OR-ambiguous hybrid referral rule.

Conformal layer: calibrated on the already-existing scaffold-val fold,
evaluated on the locked scaffold-test set. Nonconformity score for a
hypothesized label y is alpha(x, y) = 1 - p_hat(y | x) (the LAC score),
with separate (Mondrian, class-conditional) calibration pools for y=0 and
y=1, built from the val fold. For significance level alpha, the prediction
set for a test point includes label y iff its conformal p-value exceeds
alpha. Reports, for alpha = 0.05 to 0.30:
  - empirical coverage (fraction of test points whose set contains the true
    label), overall and per class (the Mondrian coverage guarantee is
    per-class, not just marginal)
  - the fraction of singleton, empty, and ambiguous (both-class) sets

Hybrid rule: refer a chemical if its margin (|p-0.5|, the adopted primary
referral signal, score stored as threshold_distance = -|p-0.5| elsewhere so
here it's just directly recomputed) places it in the bottom ~20% by
confidence, OR its conformal set is ambiguous/empty at a chosen alpha.
Compared against margin-alone and conformal-alone at the matched resulting
coverage, same 2,000-resample bootstrap convention as the rest of this
project (seed 42).
"""
import numpy as np
import pandas as pd
import joblib
from sklearn.metrics import roc_auc_score

SEED = 42
RNG = np.random.default_rng(SEED)
N_BOOT = 2000
THRESHOLD = 0.5
ALPHAS = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30]
HYBRID_ALPHA = 0.20  # significance level used for the "ambiguous" flag in the hybrid rule

DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
MODEL_PATH = "models/scaffold_random_forest.joblib"
COVERAGE_OUT = "data/processed/step2_conformal_coverage.csv"
HYBRID_OUT = "data/processed/step2_hybrid_referral_results.csv"

FP_COLS = [f"ecfp4_{i}" for i in range(2048)]
DESCRIPTOR_COLS = [
    "mol_weight", "logp", "tpsa", "hbd", "hba",
    "rotatable_bonds", "aromatic_rings", "heavy_atoms", "fraction_csp3",
]
FEATURE_COLS = FP_COLS + DESCRIPTOR_COLS


def build_calibration_pools(p_val, y_val):
    alpha_val = np.where(y_val == 1, 1 - p_val, p_val)
    pool1 = np.sort(alpha_val[y_val == 1])
    pool0 = np.sort(alpha_val[y_val == 0])
    return pool0, pool1


def pvalue(pool, alpha_test):
    n = len(pool)
    idx = np.searchsorted(pool, alpha_test, side="left")
    n_ge = n - idx
    return (n_ge + 1) / (n + 1)


def prediction_sets(p_test, pool0, pool1, alpha):
    alpha_test_1 = 1 - p_test
    alpha_test_0 = p_test
    p1 = pvalue(pool1, alpha_test_1)
    p0 = pvalue(pool0, alpha_test_0)
    includes_1 = p1 > alpha
    includes_0 = p0 > alpha
    return includes_0, includes_1, p0, p1


def main():
    df = pd.read_csv(DATASET_PATH, low_memory=False).merge(
        pd.read_csv(SPLITS_PATH, low_memory=False), on="DTXSID", how="inner"
    )
    val = df[df.scaffold_split == "val"]
    test = df[df.scaffold_split == "test"]

    model = joblib.load(MODEL_PATH)
    p_val = model.predict_proba(val[FEATURE_COLS].values)[:, 1]
    y_val = val["label"].values
    p_test = model.predict_proba(test[FEATURE_COLS].values)[:, 1]
    y_test = test["label"].values

    pool0, pool1 = build_calibration_pools(p_val, y_val)

    rows = []
    for alpha in ALPHAS:
        inc0, inc1, p0, p1 = prediction_sets(p_test, pool0, pool1, alpha)
        set_size = inc0.astype(int) + inc1.astype(int)
        singleton = set_size == 1
        empty = set_size == 0
        ambiguous = set_size == 2

        true_included = np.where(y_test == 1, inc1, inc0)
        coverage_overall = true_included.mean()
        cov_class0 = true_included[y_test == 0].mean()
        cov_class1 = true_included[y_test == 1].mean()

        nominal = 1 - alpha
        rows.append({
            "alpha": alpha, "nominal_coverage": nominal,
            "empirical_coverage_overall": coverage_overall,
            "empirical_coverage_class0": cov_class0,
            "empirical_coverage_class1": cov_class1,
            "within_3pts_overall": abs(coverage_overall - nominal) <= 0.03,
            "pct_singleton": singleton.mean(), "pct_empty": empty.mean(), "pct_ambiguous": ambiguous.mean(),
            "pct_refer_ambiguous_or_empty": (ambiguous | empty).mean(),
        })
    coverage_table = pd.DataFrame(rows)
    coverage_table.to_csv(COVERAGE_OUT, index=False)
    print(coverage_table.to_string(index=False))

    # hybrid rule at HYBRID_ALPHA
    inc0, inc1, _, _ = prediction_sets(p_test, pool0, pool1, HYBRID_ALPHA)
    set_size = inc0.astype(int) + inc1.astype(int)
    conformal_ambiguous = (set_size != 1)  # ambiguous (2) or empty (0)

    margin_unc = -np.abs(p_test - 0.5)  # higher = more uncertain, same convention as scripts/28,30
    n = len(test)
    n_margin_refer = int(round(n * 0.20))
    margin_order = np.argsort(-margin_unc)
    margin_refer_mask = np.zeros(n, dtype=bool)
    margin_refer_mask[margin_order[:n_margin_refer]] = True

    hybrid_refer_mask = margin_refer_mask | conformal_ambiguous
    conformal_refer_mask = conformal_ambiguous

    def retained_metrics(refer_mask):
        keep = ~refer_mask
        y_sub, p_sub = y_test[keep], p_test[keep]
        y_pred_sub = (p_sub >= THRESHOLD).astype(int)
        return {
            "n_referred": int(refer_mask.sum()), "coverage_pct": 100 * keep.sum() / n,
            "n_retained": int(keep.sum()), "error_rate": (y_pred_sub != y_sub).mean(),
            "auroc": roc_auc_score(y_sub, p_sub) if len(set(y_sub)) > 1 else np.nan,
        }

    margin_result = retained_metrics(margin_refer_mask)
    conformal_result = retained_metrics(conformal_refer_mask)
    hybrid_result = retained_metrics(hybrid_refer_mask)
    print(f"\nmargin-alone (top 20% by margin referred): {margin_result}")
    print(f"conformal-alone (ambiguous/empty at alpha={HYBRID_ALPHA}): {conformal_result}")
    print(f"hybrid (margin OR conformal-ambiguous): {hybrid_result}")

    # bootstrap: compare hybrid's error rate against margin-alone and
    # conformal-alone AT THE HYBRID'S OWN RESULTING COVERAGE (recompute each
    # method's retained-error at the same coverage the hybrid produces, by
    # re-sorting each method's own uncertainty score to the same n_referred)
    n_refer_hybrid = int(hybrid_refer_mask.sum())

    def retained_error_at_n_referred(unc_score_desc_order_is_most_uncertain, n_refer):
        order = np.argsort(-unc_score_desc_order_is_most_uncertain)
        keep = np.ones(n, dtype=bool)
        keep[order[:n_refer]] = False
        y_sub, p_sub = y_test[keep], p_test[keep]
        y_pred_sub = (p_sub >= THRESHOLD).astype(int)
        return (y_pred_sub != y_sub).mean()

    conformal_score_for_ranking = np.where(conformal_ambiguous, 1.0, 0.0)  # binary: ambiguous=1 else 0, ties broken by order
    # break ties among non-ambiguous by distance from 0.5 so a well-defined top-n_refer exists
    conformal_score_for_ranking = conformal_score_for_ranking + (1 - np.abs(p_test - 0.5)) * 0.001

    margin_err_matched = retained_error_at_n_referred(margin_unc, n_refer_hybrid)
    conformal_err_matched = retained_error_at_n_referred(conformal_score_for_ranking, n_refer_hybrid)
    hybrid_err = hybrid_result["error_rate"]
    print(f"\nat matched coverage ({100*(n-n_refer_hybrid)/n:.1f}%, n_referred={n_refer_hybrid}):")
    print(f"  margin-alone error: {margin_err_matched:.4f}")
    print(f"  conformal-alone error (ambiguous-first ranking): {conformal_err_matched:.4f}")
    print(f"  hybrid error: {hybrid_err:.4f}")

    boot_diff_vs_margin, boot_diff_vs_conformal = [], []
    for _ in range(N_BOOT):
        idx = RNG.integers(0, n, size=n)
        yb, pb = y_test[idx], p_test[idx]
        hybrid_keep = ~hybrid_refer_mask[idx]
        margin_keep_matched = np.ones(n, dtype=bool)
        margin_order_b = np.argsort(-margin_unc[idx])
        margin_keep_matched[margin_order_b[:n_refer_hybrid]] = False
        conf_order_b = np.argsort(-conformal_score_for_ranking[idx])
        conf_keep_matched = np.ones(n, dtype=bool)
        conf_keep_matched[conf_order_b[:n_refer_hybrid]] = False

        def err(keep):
            y_sub, p_sub = yb[keep], pb[keep]
            y_pred_sub = (p_sub >= THRESHOLD).astype(int)
            return (y_pred_sub != y_sub).mean()

        boot_diff_vs_margin.append(err(hybrid_keep) - err(margin_keep_matched))
        boot_diff_vs_conformal.append(err(hybrid_keep) - err(conf_keep_matched))

    ci_margin = (np.percentile(boot_diff_vs_margin, 2.5), np.percentile(boot_diff_vs_margin, 97.5))
    ci_conformal = (np.percentile(boot_diff_vs_conformal, 2.5), np.percentile(boot_diff_vs_conformal, 97.5))
    print(f"\nhybrid minus margin-alone (matched coverage): diff={hybrid_err - margin_err_matched:.4f}, "
          f"95% CI ({ci_margin[0]:.4f}, {ci_margin[1]:.4f})")
    print(f"hybrid minus conformal-alone (matched coverage): diff={hybrid_err - conformal_err_matched:.4f}, "
          f"95% CI ({ci_conformal[0]:.4f}, {ci_conformal[1]:.4f})")

    pd.DataFrame([
        {"method": "margin_alone", **margin_result},
        {"method": "conformal_alone", **conformal_result},
        {"method": "hybrid", **hybrid_result},
        {"comparison": "hybrid_minus_margin_matched", "diff": hybrid_err - margin_err_matched,
         "ci_low": ci_margin[0], "ci_high": ci_margin[1]},
        {"comparison": "hybrid_minus_conformal_matched", "diff": hybrid_err - conformal_err_matched,
         "ci_low": ci_conformal[0], "ci_high": ci_conformal[1]},
    ]).to_csv(HYBRID_OUT, index=False)
    print(f"\nwrote {COVERAGE_OUT}, {HYBRID_OUT}")


if __name__ == "__main__":
    main()
