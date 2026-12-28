"""Kolliputi, round 4 (2026-12-28). Criterion B redefined: one-sided 95%
lower bound on the REDUCTION in retained false-omission rate under the
cost-weighted band, measured against the un-referred (population) rate,
on the same panel, nested bootstrap (same resample used for both
quantities, since retained is a subset of population, not an
independent sample).

Computed separately on the full 1,091-chemical test set and the
662-chemical leakage-free Deep-PK-comparison subset, each labelled.

Also dumps the plain-text values behind all four Figure 1 panels.
"""
import json
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

THRESHOLD = 0.382
COST_RATIO = (1 - THRESHOLD) / THRESHOLD
MATCH_COVERAGE = 0.80  # matched to the shipped symmetric band's realized coverage, for comparability


def canon(s):
    m = Chem.MolFromSmiles(s)
    return Chem.MolToSmiles(m) if m is not None else None


def population_for(y, p, thresh=THRESHOLD):
    neg = p < thresh
    return (y[neg].mean() if neg.sum() > 0 else np.nan), int(neg.sum())


def costband_retained_for(y, p, target_coverage, thresh=THRESHOLD):
    cost = np.where(p < thresh, p * COST_RATIO, (1 - p) * 1.0)
    order = np.argsort(cost)
    n_keep = int(round(len(y) * target_coverage))
    keep = order[:n_keep]
    y_k, p_k = y[keep], p[keep]
    neg = p_k < thresh
    FOR = y_k[neg].mean() if neg.sum() > 0 else np.nan
    return FOR, int(neg.sum()), len(keep)


def criterion_b(y, p, label, target_coverage=MATCH_COVERAGE, n_boot=5000, seed=0):
    pop_for, pop_nneg = population_for(y, p)
    ret_for, ret_nneg, n_ret = costband_retained_for(y, p, target_coverage)
    reduction = pop_for - ret_for
    print(f"\n--- {label} (n={len(y)}) ---")
    print(f"population (un-referred) FOR: {pop_for:.4f} (n_neg={pop_nneg})")
    print(f"cost-weighted band retained FOR at {target_coverage:.0%} coverage: "
          f"{ret_for:.4f} (n_neg={ret_nneg}, n_retained={n_ret})")
    print(f"reduction: {reduction:.4f}")

    rng = np.random.default_rng(seed)
    n = len(y)
    reductions = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        yb, pb = y[idx], p[idx]
        pf, _ = population_for(yb, pb)
        rf, _, _ = costband_retained_for(yb, pb, target_coverage)
        if not (np.isnan(pf) or np.isnan(rf)):
            reductions.append(pf - rf)
    reductions = np.array(reductions)
    lcb_95 = np.percentile(reductions, 5)  # one-sided 95% lower bound = 5th percentile
    print(f"nested bootstrap (n_valid={len(reductions)}): mean reduction={reductions.mean():.4f}, "
          f"one-sided 95% LCB={lcb_95:.4f}, two-sided 95% CI=[{np.percentile(reductions,2.5):.4f}, "
          f"{np.percentile(reductions,97.5):.4f}]")
    return dict(pop_for=pop_for, pop_nneg=pop_nneg, ret_for=ret_for, ret_nneg=ret_nneg,
                n_ret=n_ret, reduction=reduction, lcb_95=lcb_95)


def load_662():
    with open("data/raw/deeppk_sr_mmp_results.json") as f:
        raw = f.read()
    data = json.loads(raw)
    if isinstance(data, str):
        data = json.loads(data)
    deeppk = pd.DataFrame([{"canonical_smiles": v.get("SMILES")} for v in data.values()])
    df = pd.read_csv("data/processed/step2_mmp_dataset.csv", low_memory=False).merge(
        pd.read_csv("data/processed/step2_splits.csv", low_memory=False), on="DTXSID", how="inner")
    test = df[df.scaffold_split == "test"][["DTXSID", "canonical_smiles", "label"]]
    merged = test.merge(deeppk, on="canonical_smiles", how="inner")
    merged["canon"] = merged.canonical_smiles.apply(canon)
    dpk_train = pd.read_csv("data/raw/deeppk_sr_mmp/sr_mmp_train.csv")
    dpk_val = pd.read_csv("data/raw/deeppk_sr_mmp/sr_mmp_val.csv")
    dpk_train["canon"] = dpk_train.smiles_standarized.apply(canon)
    dpk_val["canon"] = dpk_val.smiles_standarized.apply(canon)
    trainval = set(dpk_train.canon.dropna()) | set(dpk_val.canon.dropna())
    fair = merged[~merged.canon.isin(trainval)].drop_duplicates("canon")
    preds = pd.read_csv("data/processed/step2_predictions.csv", low_memory=False)
    ours = preds[(preds.regime == "scaffold") & (preds.model == "random_forest") & (preds.split == "test")].merge(
        test[["DTXSID", "canonical_smiles"]], on="DTXSID")
    ours["canon"] = ours.canonical_smiles.apply(canon)
    ours = ours.drop_duplicates("canon")
    j = fair.merge(ours[["canon", "predicted_proba"]], on="canon")
    assert len(j) == 662
    return j.label.values, j.predicted_proba.values


def main():
    scores = pd.read_csv("data/processed/step2_uncertainty_baseline_scores.csv")
    y_1091, p_1091 = scores.label.values, scores.predicted_proba.values
    y_662, p_662 = load_662()

    print("=" * 70)
    print("CRITERION B (redefined): reduction in retained FOR vs un-referred rate,")
    print("cost-weighted band, nested bootstrap, both populations")
    print("=" * 70)
    r1091 = criterion_b(y_1091, p_1091, "Full 1,091-chemical locked test set")
    r662 = criterion_b(y_662, p_662, "662-chemical leakage-free Deep-PK-comparison subset")

    print("\n" + "=" * 70)
    print("FIGURE 1 PLAIN-TEXT VALUES")
    print("=" * 70)

    print("\n(a) Scaffold separation:")
    print("  Random-split AUROC: 0.892")
    print("  Scaffold-held-out AUROC: 0.796")
    print("  Assay reproducibility ceiling: 0.867")

    print("\n(b) Referral decision (shipped 0.382 threshold, symmetric band, 20% referred):")
    all_for, all_nneg = population_for(y_1091, p_1091)
    yhat_all = (p_1091 >= THRESHOLD).astype(int)
    err_all = np.mean(yhat_all != y_1091)
    margin = np.abs(p_1091 - 0.5)
    retain_mask = margin > 0.082
    y_ret, p_ret = y_1091[retain_mask], p_1091[retain_mask]
    yhat_ret = (p_ret >= THRESHOLD).astype(int)
    err_ret = np.mean(yhat_ret != y_ret)
    y_ref, p_ref = y_1091[~retain_mask], p_1091[~retain_mask]
    yhat_ref = (p_ref >= THRESHOLD).astype(int)
    err_ref = np.mean(yhat_ref != y_ref)
    print(f"  All (n={len(y_1091)}): error rate {err_all:.4f}")
    print(f"  Predict/retained (n={retain_mask.sum()}): error rate {err_ret:.4f}")
    print(f"  Refer (n={(~retain_mask).sum()}): error rate {err_ref:.4f}")

    print("\n(c) Risk-coverage curves at 0.382, six methods (coverage_pct, error_rate):")
    curves = pd.read_csv("data/processed/step2_uncertainty_baseline_curves_0382.csv")
    for method in ["threshold_distance", "model_disagreement", "conformal_nonconformity",
                   "random", "mean_5nn_distance", "max_tanimoto_similarity"]:
        sub = curves[curves.method == method].sort_values("coverage_pct")
        vals = ", ".join(f"{int(r.coverage_pct)}%:{r.error_rate:.4f}" for _, r in sub.iterrows())
        print(f"  {method}: {vals}")

    print("\n(d) Calibration plot, 10 equal-width bins (mean_pred, frac_active, n):")
    y_cal = scores.label.values
    p_cal = scores.predicted_proba.values
    bins = np.linspace(0, 1, 11)
    bin_idx = np.clip(np.digitize(p_cal, bins) - 1, 0, 9)
    ece = 0.0
    for b in range(10):
        mask = bin_idx == b
        if mask.sum() == 0:
            continue
        mp, fp_, nb = p_cal[mask].mean(), y_cal[mask].mean(), mask.sum()
        ece += (nb / len(p_cal)) * abs(mp - fp_)
        print(f"  bin {b}: mean_pred={mp:.4f}, frac_active={fp_:.4f}, n={nb}")
    print(f"  ECE: {ece:.4f}")


if __name__ == "__main__":
    main()
