"""Kolliputi follow-up on Priority 1 item 1 (2026-12-23, same-day reply to the
cytotoxicity specificity result).

The decisive test: apply the cytotoxicity model's own probabilities to the
true MMP labels, restricted to the same cytotoxicity-negative subset (n=655)
already used for the MMP model's 0.777. If the cytotoxicity model also lands
near 0.78 there, the shared cross-model signal (0.783 both ways) is not
specific to MMP and the specificity claim does not survive. If it falls
toward chance while the MMP model holds, there is genuine MMP-specific
signal beyond generic cytotoxicity/bioactivity.

Also computes, in the same pass: MMP prevalence in the cytotoxicity-negative
subset (needed to interpret every AUPRC), bootstrap 95% CIs (2,000 resamples,
seed 42) on the MMP-model and cytotox-model AUROCs within that subset and on
their paired difference, and a comparison of the 838 dual-labeled chemicals
against the 253 MMP-test chemicals that lack a cytotoxicity label (MMP
prevalence and basic composition), since the overlap set is not guaranteed to
be a random sample of the original 1,091.
"""
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score

SEED = 42
RNG = np.random.default_rng(SEED)
N_BOOT = 2000

SCATTER_PATH = "data/processed/step2_cytotox_specificity_scatter.csv"
MMP_DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
MMP_PREDICTIONS_PATH = "data/processed/step2_predictions.csv"


def bootstrap_auroc_diff(y, p_a, p_b, n_boot=N_BOOT):
    n = len(y)
    aurocs_a, aurocs_b, diffs = [], [], []
    for _ in range(n_boot):
        idx = RNG.integers(0, n, size=n)
        yb = y[idx]
        if len(set(yb)) < 2:
            continue
        a = roc_auc_score(yb, p_a[idx])
        b = roc_auc_score(yb, p_b[idx])
        aurocs_a.append(a)
        aurocs_b.append(b)
        diffs.append(a - b)
    return np.array(aurocs_a), np.array(aurocs_b), np.array(diffs)


def ci(arr):
    return np.percentile(arr, 2.5), np.percentile(arr, 97.5)


def main():
    scatter = pd.read_csv(SCATTER_PATH, low_memory=False)
    print(f"joint test population: {len(scatter)}")

    neg = scatter[scatter["cytotox_true"] == 0].copy()
    n_neg = len(neg)
    prevalence_neg = neg["mmp_true"].mean()
    prevalence_full = scatter["mmp_true"].mean()
    print(f"cytotoxicity-negative subset n={n_neg}, MMP prevalence={prevalence_neg:.4f} "
          f"({int(neg['mmp_true'].sum())}/{n_neg})")
    print(f"full joint population n={len(scatter)}, MMP prevalence={prevalence_full:.4f}")

    # the decisive test
    mmp_auroc = roc_auc_score(neg["mmp_true"], neg["mmp_proba"])
    mmp_auprc = average_precision_score(neg["mmp_true"], neg["mmp_proba"])
    cytotox_on_mmp_auroc = roc_auc_score(neg["mmp_true"], neg["cytotox_proba"])
    cytotox_on_mmp_auprc = average_precision_score(neg["mmp_true"], neg["cytotox_proba"])
    print(f"\nDECISIVE TEST (both scored against true MMP label, within cytotox-negative subset, n={n_neg}):")
    print(f"  MMP model:       AUROC={mmp_auroc:.4f}  AUPRC={mmp_auprc:.4f}  (prevalence={prevalence_neg:.4f})")
    print(f"  Cytotox model:   AUROC={cytotox_on_mmp_auroc:.4f}  AUPRC={cytotox_on_mmp_auprc:.4f}  (prevalence={prevalence_neg:.4f})")

    y = neg["mmp_true"].values
    p_mmp = neg["mmp_proba"].values
    p_cytotox = neg["cytotox_proba"].values
    a_boot, b_boot, diff_boot = bootstrap_auroc_diff(y, p_mmp, p_cytotox)
    mmp_ci = ci(a_boot)
    cytotox_ci = ci(b_boot)
    diff_ci = ci(diff_boot)
    print(f"\n  MMP AUROC within cytotox-negative: {mmp_auroc:.4f}  95% CI ({mmp_ci[0]:.4f}, {mmp_ci[1]:.4f})")
    print(f"  Cytotox-on-MMP AUROC within cytotox-negative: {cytotox_on_mmp_auroc:.4f}  "
          f"95% CI ({cytotox_ci[0]:.4f}, {cytotox_ci[1]:.4f})")
    print(f"  Paired difference (MMP minus cytotox-on-MMP): {mmp_auroc - cytotox_on_mmp_auroc:.4f}  "
          f"95% CI ({diff_ci[0]:.4f}, {diff_ci[1]:.4f})")
    print(f"  Acceptance 0.72 criterion: lower bound of MMP AUROC 95% CI = {mmp_ci[0]:.4f} "
          f"-> {'CLEARS 0.72' if mmp_ci[0] >= 0.72 else 'DOES NOT CLEAR 0.72'}")

    # population comparison: 838 dual-labeled vs the 253 MMP-test chemicals with no cytotox label
    mmp_dataset = pd.read_csv(MMP_DATASET_PATH, low_memory=False)
    mmp_preds = pd.read_csv(MMP_PREDICTIONS_PATH, low_memory=False)
    mmp_test_ids = set(
        mmp_preds[(mmp_preds.regime == "scaffold") & (mmp_preds.model == "random_forest")
                  & (mmp_preds.split == "test")]["DTXSID"]
    )
    dual_ids = set(scatter["DTXSID"])
    excluded_ids = mmp_test_ids - dual_ids
    print(f"\nMMP test set: {len(mmp_test_ids)} total, {len(dual_ids)} dual-labeled, {len(excluded_ids)} excluded (no cytotox label)")

    mmp_true_lookup = mmp_dataset.set_index("DTXSID")["label"]
    excluded_labels = mmp_true_lookup.reindex(list(excluded_ids)).dropna()
    dual_labels = mmp_true_lookup.reindex(list(dual_ids)).dropna()
    print(f"  dual-labeled (n={len(dual_labels)}) MMP prevalence: {dual_labels.mean():.4f} ({int(dual_labels.sum())} active)")
    print(f"  excluded (n={len(excluded_labels)}) MMP prevalence: {excluded_labels.mean():.4f} ({int(excluded_labels.sum())} active)")

    out = pd.DataFrame([{
        "n_cytotox_negative": n_neg,
        "mmp_prevalence_in_cytotox_negative": prevalence_neg,
        "mmp_model_auroc": mmp_auroc, "mmp_model_auroc_ci_low": mmp_ci[0], "mmp_model_auroc_ci_high": mmp_ci[1],
        "mmp_model_auprc": mmp_auprc,
        "cytotox_model_on_mmp_auroc": cytotox_on_mmp_auroc,
        "cytotox_model_on_mmp_auroc_ci_low": cytotox_ci[0], "cytotox_model_on_mmp_auroc_ci_high": cytotox_ci[1],
        "cytotox_model_on_mmp_auprc": cytotox_on_mmp_auprc,
        "paired_diff": mmp_auroc - cytotox_on_mmp_auroc,
        "paired_diff_ci_low": diff_ci[0], "paired_diff_ci_high": diff_ci[1],
        "dual_labeled_n": len(dual_labels), "dual_labeled_mmp_prevalence": dual_labels.mean(),
        "excluded_n": len(excluded_labels), "excluded_mmp_prevalence": excluded_labels.mean(),
    }])
    out.to_csv("data/processed/step2_decisive_specificity_followup.csv", index=False)
    print("\nwrote data/processed/step2_decisive_specificity_followup.csv")


if __name__ == "__main__":
    main()
