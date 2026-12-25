"""Kolliputi follow-up (2026-12-24, late): are the 428 chemicals that overlap
Deep-PK's train/val set systematically easier for OUR model too, not just for
Deep-PK? If so, the 39% leakage finding is partly a "these are just easier
chemicals" story rather than purely a Deep-PK-specific memorization story.

Reuses the exact merge/canonicalization logic from scripts/45_deeppk_comparison.py
so the overlap/non-overlap partition is identical to the one already reported.
"""
import json
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from sklearn.metrics import roc_auc_score, confusion_matrix
from sklearn.utils import resample

RDLogger.DisableLog("rdApp.*")

DEEPPK_RESULTS_PATH = "data/raw/deeppk_sr_mmp_results.json"
DEEPPK_TRAIN_PATH = "data/raw/deeppk_sr_mmp/sr_mmp_train.csv"
DEEPPK_VAL_PATH = "data/raw/deeppk_sr_mmp/sr_mmp_val.csv"
DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
PREDICTIONS_PATH = "data/processed/step2_predictions.csv"
THRESHOLD = 0.382
N_BOOT = 5000
SEED = 0


def canon(s):
    m = Chem.MolFromSmiles(s)
    return Chem.MolToSmiles(m) if m is not None else None


def metrics(y, p, thresh=THRESHOLD):
    y_pred = (p >= thresh).astype(int)
    auroc = roc_auc_score(y, p)
    tn, fp, fn, tp = confusion_matrix(y, y_pred).ravel()
    sens, spec = tp / (tp + fn), tn / (tn + fp)
    err = (fp + fn) / len(y)
    return dict(n=len(y), prevalence=y.mean(), error_rate=err, auroc=auroc,
                ccr=(sens + spec) / 2, sens=sens, spec=spec)


def bootstrap_diff(y_a, p_a, y_b, p_b, metric_fn, n_boot=N_BOOT, seed=SEED):
    rng = np.random.default_rng(seed)
    diffs = []
    for _ in range(n_boot):
        ia = rng.integers(0, len(y_a), len(y_a))
        ib = rng.integers(0, len(y_b), len(y_b))
        diffs.append(metric_fn(y_a[ia], p_a[ia]) - metric_fn(y_b[ib], p_b[ib]))
    diffs = np.array(diffs)
    return np.mean(diffs), np.percentile(diffs, 2.5), np.percentile(diffs, 97.5)


def main():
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

    merged["overlap"] = merged.canon.isin(dpk_trainval)
    print(f"merged n={len(merged)}, overlap n={merged.overlap.sum()}, "
          f"non-overlap n={(~merged.overlap).sum()}")

    preds = pd.read_csv(PREDICTIONS_PATH, low_memory=False)
    our_preds = preds[(preds.regime == "scaffold") & (preds.model == "random_forest") & (preds.split == "test")]
    our_preds = our_preds.merge(test[["DTXSID", "canonical_smiles"]], on="DTXSID")
    our_preds["canon"] = our_preds.canonical_smiles.apply(canon)

    joined = our_preds.merge(merged[["canon", "overlap"]].drop_duplicates("canon"), on="canon", how="inner")
    print(f"joined to our predictions: n={len(joined)}")

    overlap_grp = joined[joined.overlap]
    clean_grp = joined[~joined.overlap]

    y_ov, p_ov = overlap_grp.label.values, overlap_grp.predicted_proba.values
    y_cl, p_cl = clean_grp.label.values, clean_grp.predicted_proba.values

    m_ov = metrics(y_ov, p_ov)
    m_cl = metrics(y_cl, p_cl)

    print("\nOUR MODEL, split by Deep-PK overlap status:")
    print(f"  overlap (n={m_ov['n']}):     prevalence={m_ov['prevalence']:.3f}  "
          f"error_rate={m_ov['error_rate']:.4f}  AUROC={m_ov['auroc']:.4f}  CCR={m_ov['ccr']:.4f}")
    print(f"  non-overlap (n={m_cl['n']}): prevalence={m_cl['prevalence']:.3f}  "
          f"error_rate={m_cl['error_rate']:.4f}  AUROC={m_cl['auroc']:.4f}  CCR={m_cl['ccr']:.4f}")

    def auroc_fn(y, p):
        if len(np.unique(y)) < 2:
            return np.nan
        return roc_auc_score(y, p)

    def err_fn(y, p):
        return np.mean((p >= THRESHOLD).astype(int) != y)

    auroc_diff, auroc_lo, auroc_hi = bootstrap_diff(y_ov, p_ov, y_cl, p_cl, auroc_fn)
    err_diff, err_lo, err_hi = bootstrap_diff(y_ov, p_ov, y_cl, p_cl, err_fn)

    print(f"\nBootstrap (overlap minus non-overlap), n_boot={N_BOOT}:")
    print(f"  AUROC diff:      {auroc_diff:+.4f}  95% CI [{auroc_lo:+.4f}, {auroc_hi:+.4f}]")
    print(f"  error_rate diff: {err_diff:+.4f}  95% CI [{err_lo:+.4f}, {err_hi:+.4f}]")

    verdict = "CI excludes zero" if (auroc_lo > 0 or auroc_hi < 0) else "CI includes zero, not distinguishable"
    print(f"\nVerdict (AUROC): {verdict}")
    verdict_err = "CI excludes zero" if (err_lo > 0 or err_hi < 0) else "CI includes zero, not distinguishable"
    print(f"Verdict (error rate): {verdict_err}")


if __name__ == "__main__":
    main()
