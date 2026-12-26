"""Kolliputi, three-reviews round (2026-12-25).

Item THREE: apply the referral rule to Deep-PK's own continuous scores
and compare against ours, at matched coverage, on the leakage-free
662-chemical subset.

Item FOUR: sweep referral rates 10/20/30/40/50%, report retained FOR
and coverage at each, for our model at the shipped 0.382 threshold.
Then the preliminary asymmetric cost-weighted referral band, cost
ratio ~1.6 (implied by the 0.382 threshold), compared against the
current symmetric band at matched coverage.
"""
import json
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from sklearn.metrics import roc_auc_score

RDLogger.DisableLog("rdApp.*")

THRESHOLD = 0.382
COST_RATIO = (1 - THRESHOLD) / THRESHOLD  # C_FN / C_FP implied by the shipped threshold
COVERAGE_GRID = [90, 80, 70, 60, 50]

DEEPPK_RESULTS_PATH = "data/raw/deeppk_sr_mmp_results.json"
DEEPPK_TRAIN_PATH = "data/raw/deeppk_sr_mmp/sr_mmp_train.csv"
DEEPPK_VAL_PATH = "data/raw/deeppk_sr_mmp/sr_mmp_val.csv"
DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
PREDICTIONS_PATH = "data/processed/step2_predictions.csv"
SCORES_PATH = "data/processed/step2_uncertainty_baseline_scores.csv"


def canon(s):
    m = Chem.MolFromSmiles(s)
    return Chem.MolToSmiles(m) if m is not None else None


def retained_for(y, p, thresh, coverage_pct, uncertainty_fn):
    """Referral by uncertainty_fn (higher = more uncertain = referred first).
    Returns retained FOR, retained error rate, and n_negcall at this coverage."""
    unc = uncertainty_fn(p)
    order = np.argsort(-unc)  # sorted most-uncertain to least-uncertain
    n_keep = int(round(len(y) * coverage_pct / 100))
    keep_idx = order[-n_keep:]  # tail = least uncertain = retained
    y_k, p_k = y[keep_idx], p[keep_idx]
    yhat_k = (p_k >= thresh).astype(int)
    err = np.mean(yhat_k != y_k)
    neg = p_k < thresh
    n_neg = neg.sum()
    FOR = y_k[neg].mean() if n_neg > 0 else np.nan
    return FOR, err, n_neg, len(y_k)


def main():
    # ============ ITEM THREE: Deep-PK referral head-to-head, leakage-free subset ============
    print("=" * 70)
    print("ITEM THREE: referral rule applied to Deep-PK's own scores vs ours")
    print("(leakage-free 662-chemical subset)")
    print("=" * 70)

    with open(DEEPPK_RESULTS_PATH) as f:
        raw = f.read()
    data = json.loads(raw)
    if isinstance(data, str):
        data = json.loads(data)
    deeppk = pd.DataFrame([
        {"canonical_smiles": v.get("SMILES"),
         "sr_mmp_pred": v.get("[Toxicity/SR-MMP] Predictions"),
         "sr_mmp_prob": v.get("[Toxicity/SR-MMP] Probability")}
        for v in data.values()
    ])
    consistency = (deeppk.sr_mmp_pred == "Toxic") == (deeppk.sr_mmp_prob >= 0.5)
    print(f"Deep-PK pred-label vs prob>=0.5 consistency: {consistency.mean():.4f} "
          f"({consistency.sum()}/{len(consistency)}) -- confirms 0.5 is their implied threshold")

    df = pd.read_csv(DATASET_PATH, low_memory=False).merge(
        pd.read_csv(SPLITS_PATH, low_memory=False), on="DTXSID", how="inner"
    )
    test = df[df.scaffold_split == "test"][["DTXSID", "canonical_smiles", "label"]]
    merged = test.merge(deeppk, on="canonical_smiles", how="inner")
    merged["canon"] = merged.canonical_smiles.apply(canon)

    dpk_train = pd.read_csv(DEEPPK_TRAIN_PATH)
    dpk_val = pd.read_csv(DEEPPK_VAL_PATH)
    dpk_train["canon"] = dpk_train.smiles_standarized.apply(canon)
    dpk_val["canon"] = dpk_val.smiles_standarized.apply(canon)
    dpk_trainval = set(dpk_train.canon.dropna()) | set(dpk_val.canon.dropna())
    fair = merged[~merged.canon.isin(dpk_trainval)].copy()
    assert len(fair) == 662, f"expected 662 leakage-free chemicals, got {len(fair)}"

    preds = pd.read_csv(PREDICTIONS_PATH, low_memory=False)
    our_preds = preds[(preds.regime == "scaffold") & (preds.model == "random_forest") & (preds.split == "test")]
    our_preds = our_preds.merge(test[["DTXSID", "canonical_smiles"]], on="DTXSID")
    our_preds["canon"] = our_preds.canonical_smiles.apply(canon)
    ours_fair = our_preds[our_preds.canon.isin(fair.canon)].drop_duplicates("canon")
    fair_unique = fair.drop_duplicates("canon")
    joined = fair_unique.merge(ours_fair[["canon", "predicted_proba"]], on="canon", how="inner")
    print(f"n in head-to-head: {len(joined)}")

    y = joined.label.values
    p_ours = joined.predicted_proba.values
    p_dpk = joined.sr_mmp_prob.values

    print(f"\n{'coverage':>9} | {'ours FOR':>9} {'ours err':>9} {'ours n_neg':>11} | "
          f"{'DeepPK FOR':>10} {'DeepPK err':>10} {'DeepPK n_neg':>13}")
    for cov in [100] + COVERAGE_GRID:
        for_o, err_o, nneg_o, n_o = retained_for(y, p_ours, THRESHOLD, cov, lambda p: -np.abs(p - 0.5))
        for_d, err_d, nneg_d, n_d = retained_for(y, p_dpk, 0.5, cov, lambda p: -np.abs(p - 0.5))
        for_o_s = f"{for_o:.4f}" if not np.isnan(for_o) else "n/a"
        for_d_s = f"{for_d:.4f}" if not np.isnan(for_d) else "n/a"
        print(f"{cov:>8}% | {for_o_s:>9} {err_o:>9.4f} {nneg_o:>11} | {for_d_s:>10} {err_d:>10.4f} {nneg_d:>13}")

    auroc_ours = roc_auc_score(y, p_ours)
    auroc_dpk = roc_auc_score(y, p_dpk)
    print(f"\n(reference) AUROC ours={auroc_ours:.4f}, Deep-PK={auroc_dpk:.4f} on this n={len(joined)} subset")

    # ============ ITEM FOUR: referral-rate sweep on our full locked test set ============
    print("\n" + "=" * 70)
    print("ITEM FOUR: referral-rate sweep (10/20/30/40/50%), our model, full test set")
    print("=" * 70)
    scores = pd.read_csv(SCORES_PATH)
    y_full = scores["label"].values
    p_full = scores["predicted_proba"].values
    print(f"{'referral %':>11} | {'coverage %':>11} | {'retained FOR':>13} {'retained err':>13} {'n_negcall':>10}")
    for cov in COVERAGE_GRID:
        for_v, err_v, nneg_v, n_v = retained_for(y_full, p_full, THRESHOLD, cov, lambda p: -np.abs(p - 0.5))
        for_s = f"{for_v:.4f}" if not np.isnan(for_v) else "n/a"
        print(f"{100-cov:>10}% | {cov:>10}% | {for_s:>13} {err_v:>13.4f} {nneg_v:>10}")

    # ============ asymmetric cost-weighted referral band, preliminary ============
    print("\n" + "=" * 70)
    print(f"ASYMMETRIC COST-WEIGHTED REFERRAL (preliminary), cost ratio C_FN/C_FP = {COST_RATIO:.3f}")
    print("=" * 70)
    print("Expected-cost-of-deciding-now score: cost(p) = p*C_FN if p<0.382 else (1-p)*C_FP,")
    print("C_FP normalized to 1. Refer the highest-cost chemicals first (asymmetric band),")
    print("compared against the current symmetric |p-0.5| band, at matched coverage.")

    C_FP = 1.0
    C_FN = COST_RATIO

    def cost_score(p):
        return np.where(p < THRESHOLD, p * C_FN, (1 - p) * C_FP)

    def realized_cost(y, p, thresh=THRESHOLD):
        yhat = (p >= thresh).astype(int)
        fp = np.sum((y == 0) & (yhat == 1))
        fn = np.sum((y == 1) & (yhat == 0))
        return (fp * C_FP + fn * C_FN) / len(y)

    print(f"\n{'coverage':>9} | {'symmetric FOR':>14} {'symmetric cost/n':>17} | "
          f"{'asymmetric FOR':>15} {'asymmetric cost/n':>18}")
    for cov in COVERAGE_GRID:
        n_keep = int(round(len(y_full) * cov / 100))

        unc_sym = np.abs(p_full - 0.5)
        order_sym = np.argsort(unc_sym)  # ascending = most confident first = keep these
        keep_sym = order_sym[:n_keep]
        for_sym, err_sym, nneg_sym, _ = retained_for(y_full, p_full, THRESHOLD, cov, lambda p: -np.abs(p - 0.5))
        cost_sym = realized_cost(y_full[keep_sym], p_full[keep_sym])

        unc_asym = cost_score(p_full)
        order_asym = np.argsort(unc_asym)  # ascending = lowest expected cost first = keep these
        keep_asym = order_asym[:n_keep]
        yhat_asym = (p_full[keep_asym] >= THRESHOLD).astype(int)
        neg_asym = p_full[keep_asym] < THRESHOLD
        for_asym = y_full[keep_asym][neg_asym].mean() if neg_asym.sum() > 0 else np.nan
        cost_asym = realized_cost(y_full[keep_asym], p_full[keep_asym])

        for_sym_s = f"{for_sym:.4f}" if not np.isnan(for_sym) else "n/a"
        for_asym_s = f"{for_asym:.4f}" if not np.isnan(for_asym) else "n/a"
        print(f"{cov:>8}% | {for_sym_s:>14} {cost_sym:>17.4f} | {for_asym_s:>15} {cost_asym:>18.4f}")


if __name__ == "__main__":
    main()
