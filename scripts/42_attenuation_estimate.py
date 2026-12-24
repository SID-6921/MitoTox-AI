"""Kolliputi follow-up (2026-12-24): estimate Refer-vs-Predict gap attenuation
by splitting the locked test set into scaffold-disjoint subsets and measuring
how much the gap moves across them. Holds assay and lab fixed, varies only
the chemistry; a lower bound on prospective attenuation, not an estimate of
assay/lab/procedure effects.

Caveat found while running this: within the locked test set, every one of
the 1,091 chemicals already has a unique Bemis-Murcko scaffold (a consequence
of the original scaffold-split algorithm preferentially routing large shared-
scaffold groups to train). So "scaffold-disjoint folds" here reduces to
random chemical-level folds, not genuinely distinct chemotype neighborhoods.
Still a valid lower bound on sampling variability, just a weaker one than
"scaffold-disjoint" might imply.
"""
import pandas as pd
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")
SEED = 42
THRESH = 0.382
K = 5

DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
SCORES_PATH = "data/processed/step2_uncertainty_baseline_scores.csv"


def murcko_scaffold(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    return Chem.MolToSmiles(scaffold) if scaffold is not None else ""


def main():
    df = pd.read_csv(DATASET_PATH, low_memory=False).merge(
        pd.read_csv(SPLITS_PATH, low_memory=False), on="DTXSID", how="inner"
    )
    test = df[df.scaffold_split == "test"].copy().reset_index(drop=True)
    scores = pd.read_csv(SCORES_PATH, low_memory=False)
    assert len(test) == len(scores)
    test["predicted_proba"] = scores["predicted_proba"].values
    test["threshold_distance"] = scores["threshold_distance"].values
    test["y_pred"] = (test["predicted_proba"] >= THRESH).astype(int)
    test["_scaffold"] = test["canonical_smiles"].apply(murcko_scaffold)

    n = len(test)
    unc_order = np.argsort(-test["threshold_distance"].values)
    n_refer_global = int(round(n * 0.20))
    referred_idx = set(test.index[unc_order[:n_refer_global]])
    test["referred"] = test.index.isin(referred_idx)
    print(f"total n={n}, globally referred={test.referred.sum()} ({100*test.referred.mean():.1f}%)")

    scaffolds = list(test["_scaffold"].unique())
    rng = np.random.default_rng(SEED)
    perm = rng.permutation(len(scaffolds))
    scaffolds_shuffled = [scaffolds[i] for i in perm]
    fold_assignment = {s: i % K for i, s in enumerate(scaffolds_shuffled)}
    test["_fold"] = test["_scaffold"].map(fold_assignment)

    assert test["_fold"].isna().sum() == 0
    scaffold_to_folds = test.groupby("_scaffold")["_fold"].nunique()
    assert (scaffold_to_folds == 1).all(), "a scaffold spans multiple folds"
    print(f"scaffold-disjointness verified: {len(scaffolds)} unique scaffolds, {K} folds")

    gaps = []
    for fold in range(K):
        sub = test[test["_fold"] == fold]
        refer_sub = sub[sub.referred]
        predict_sub = sub[~sub.referred]
        refer_err = (refer_sub.y_pred != refer_sub.label).mean()
        predict_err = (predict_sub.y_pred != predict_sub.label).mean()
        gap = 100 * (refer_err - predict_err)
        gaps.append(gap)
        print(f"fold {fold}: n={len(sub)} (refer={len(refer_sub)}, predict={len(predict_sub)}), "
              f"refer_err={100*refer_err:.1f}%, predict_err={100*predict_err:.1f}%, gap={gap:.1f} pts")

    print(f"\ngap range across folds: {min(gaps):.1f} to {max(gaps):.1f} points "
          f"(spread={max(gaps)-min(gaps):.1f})")
    print("overall (whole test set) gap for reference: 38.21 points")


if __name__ == "__main__":
    main()
