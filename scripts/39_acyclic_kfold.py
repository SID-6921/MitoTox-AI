"""Kolliputi follow-up (2026-12-24): acyclic coverage gap remedy.

k-fold cross-validation restricted to the 1,626 acyclic MMP-population
chemicals (all currently in train, zero in val/test since the scaffold-split
algorithm buckets every acyclic chemical into one giant empty-scaffold
group). Reported explicitly as an INTERNAL estimate, not held-out
performance in the same sense as the locked 0.796 scaffold-test result.

Design: 5-fold split of the acyclic chemicals only (random, since there is
no scaffold structure to stratify by - they already share one "scaffold").
For each fold, train on (all non-acyclic training chemicals) + (the other 4
acyclic folds), evaluate on the held-out acyclic fold. This simulates what
would have happened had acyclics been properly held out, using the same
population the deployed model actually trains on.
"""
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score, average_precision_score
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")
SEED = 42

DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
FP_COLS = [f"ecfp4_{i}" for i in range(2048)]
DESCRIPTOR_COLS = ["mol_weight", "logp", "tpsa", "hbd", "hba",
                    "rotatable_bonds", "aromatic_rings", "heavy_atoms", "fraction_csp3"]
FEATURE_COLS = FP_COLS + DESCRIPTOR_COLS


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
    df["_scaffold"] = df["canonical_smiles"].apply(murcko_scaffold)
    df["_acyclic"] = df["_scaffold"] == ""

    train = df[df.scaffold_split == "train"]
    acyclic_train = train[train._acyclic]
    nonacyclic_train = train[~train._acyclic]
    print(f"acyclic training chemicals: {len(acyclic_train)}, "
          f"non-acyclic training chemicals: {len(nonacyclic_train)}")
    print(f"acyclic active rate: {acyclic_train.label.mean():.4f}")

    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
    all_y, all_p = [], []
    for fold, (train_idx, held_idx) in enumerate(skf.split(acyclic_train, acyclic_train.label)):
        held_fold = acyclic_train.iloc[held_idx]
        other_acyclic_folds = acyclic_train.iloc[train_idx]
        fold_train = pd.concat([nonacyclic_train, other_acyclic_folds], ignore_index=True)

        model = RandomForestClassifier(n_estimators=500, max_depth=None,
                                        class_weight="balanced", random_state=SEED, n_jobs=-1)
        model.fit(fold_train[FEATURE_COLS].values, fold_train["label"].values)
        p_held = model.predict_proba(held_fold[FEATURE_COLS].values)[:, 1]

        all_y.extend(held_fold["label"].values)
        all_p.extend(p_held)
        fold_auroc = roc_auc_score(held_fold.label, p_held) if held_fold.label.nunique() > 1 else float("nan")
        print(f"fold {fold}: n={len(held_fold)}, n_active={held_fold.label.sum()}, AUROC={fold_auroc:.4f}")

    all_y, all_p = np.array(all_y), np.array(all_p)
    pooled_auroc = roc_auc_score(all_y, all_p)
    pooled_auprc = average_precision_score(all_y, all_p)
    print(f"\npooled internal CV estimate (acyclic chemicals, n={len(all_y)}): "
          f"AUROC={pooled_auroc:.4f}, AUPRC={pooled_auprc:.4f}, prevalence={all_y.mean():.4f}")

    rng = np.random.default_rng(SEED)
    n = len(all_y)
    boot = []
    for _ in range(2000):
        idx = rng.integers(0, n, size=n)
        yb = all_y[idx]
        if len(set(yb)) < 2:
            continue
        boot.append(roc_auc_score(yb, all_p[idx]))
    print(f"bootstrap 95% CI: ({np.percentile(boot,2.5):.4f}, {np.percentile(boot,97.5):.4f})")

    out = pd.DataFrame({"label": all_y, "predicted_proba": all_p})
    out.to_csv("data/processed/step2_acyclic_internal_cv.csv", index=False)


if __name__ == "__main__":
    main()
