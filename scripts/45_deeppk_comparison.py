"""Kolliputi follow-up (2026-12-24, evening): head-to-head against Deep-PK's
SR-MMP model (our exact endpoint), scored via their public API on our 1,091
scaffold-held-out test chemicals.

Caught before reporting: Deep-PK publishes its own train/val/test split
files (https://biosig.lab.uq.edu.au/deeppk/data, sr_mmp.zip). 428 of our
1,091 "held-out" test chemicals (39.2%) are canonically identical to
chemicals in Deep-PK's own training or validation set. The naive comparison
on the full 1,090-chemical overlap (AUROC 0.857 Deep-PK vs. 0.795 ours) is
invalid: it is inflated by Deep-PK's memorization of over a third of what we
are calling "held out." Restricting to the 662 chemicals genuinely absent
from Deep-PK's train+val gives the fair comparison, reported below.
"""
import json
import pandas as pd
import numpy as np
from rdkit import Chem, RDLogger
from sklearn.metrics import roc_auc_score, confusion_matrix

RDLogger.DisableLog("rdApp.*")

DEEPPK_RESULTS_PATH = "data/raw/deeppk_sr_mmp_results.json"
DEEPPK_TRAIN_PATH = "data/raw/deeppk_sr_mmp/sr_mmp_train.csv"
DEEPPK_VAL_PATH = "data/raw/deeppk_sr_mmp/sr_mmp_val.csv"
DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
PREDICTIONS_PATH = "data/processed/step2_predictions.csv"
OUT_PATH = "data/processed/deeppk_comparison_fair.csv"
THRESHOLD = 0.382


def canon(s):
    m = Chem.MolFromSmiles(s)
    return Chem.MolToSmiles(m) if m is not None else None


def metrics(y, p, y_pred):
    auroc = roc_auc_score(y, p)
    tn, fp, fn, tp = confusion_matrix(y, y_pred).ravel()
    sens, spec = tp / (tp + fn), tn / (tn + fp)
    return auroc, (sens + spec) / 2, sens, spec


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

    overlap_n = merged.canon.isin(dpk_trainval).sum()
    print(f"merged n={len(merged)}, overlapping Deep-PK train+val: {overlap_n} "
          f"({100*overlap_n/len(merged):.1f}%)")

    y, p = merged.label.values, merged.sr_mmp_prob.values
    y_pred = (merged.sr_mmp_pred == "Toxic").astype(int).values
    auroc, ccr, sens, spec = metrics(y, p, y_pred)
    print(f"\nNAIVE (includes Deep-PK's own training chemicals, invalid): "
          f"n={len(y)}, AUROC={auroc:.4f}, CCR={ccr:.4f}")

    fair = merged[~merged.canon.isin(dpk_trainval)].copy()
    fair.to_csv(OUT_PATH, index=False)
    yf, pf = fair.label.values, fair.sr_mmp_prob.values
    yf_pred = (fair.sr_mmp_pred == "Toxic").astype(int).values
    auroc_f, ccr_f, sens_f, spec_f = metrics(yf, pf, yf_pred)
    print(f"\nFAIR (genuinely unseen by Deep-PK): n={len(yf)}, "
          f"Deep-PK AUROC={auroc_f:.4f}, CCR={ccr_f:.4f} (sens={sens_f:.4f}, spec={spec_f:.4f})")

    preds = pd.read_csv(PREDICTIONS_PATH, low_memory=False)
    main_preds = preds[(preds.regime == "scaffold") & (preds.model == "random_forest") & (preds.split == "test")]
    main_preds = main_preds.merge(test[["DTXSID", "canonical_smiles"]], on="DTXSID")
    main_preds["canon"] = main_preds.canonical_smiles.apply(canon)
    ours_fair = main_preds[main_preds.canon.isin(fair.canon)]
    yo, po = ours_fair.label.values, ours_fair.predicted_proba.values
    yo_pred = (po >= THRESHOLD).astype(int)
    auroc_o, ccr_o, sens_o, spec_o = metrics(yo, po, yo_pred)
    print(f"our model, same fair subset: n={len(yo)}, "
          f"AUROC={auroc_o:.4f}, CCR={ccr_o:.4f} (sens={sens_o:.4f}, spec={spec_o:.4f})")


if __name__ == "__main__":
    main()
