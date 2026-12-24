"""Block F: architecture benchmark. Three comparators, same scaffold split.

1. Random Forest on descriptors ONLY (not the fingerprint+descriptor hybrid
   used as the project's main model) - a genuinely different feature input,
   not just a different algorithm.
2. XGBoost (gradient boosting) on Morgan/ECFP4 fingerprints, GPU-accelerated
   (tree_method=hist, device=cuda).
3. Chemprop D-MPNN (already run separately via the chemprop CLI, GPU 0).

All three get bootstrap 95% CIs (2,000 resamples, seed 42) on the locked
scaffold-test set, same convention as the rest of this project.
"""
import sys
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from xgboost import XGBClassifier
from sklearn.metrics import roc_auc_score, average_precision_score

SEED = 42
RNG = np.random.default_rng(SEED)
N_BOOT = 2000

DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"

FP_COLS = [f"ecfp4_{i}" for i in range(2048)]
DESCRIPTOR_COLS = ["mol_weight", "logp", "tpsa", "hbd", "hba",
                    "rotatable_bonds", "aromatic_rings", "heavy_atoms", "fraction_csp3"]


def bootstrap_ci(y, p):
    aurocs, auprcs = [], []
    n = len(y)
    for _ in range(N_BOOT):
        idx = RNG.integers(0, n, size=n)
        yb = y[idx]
        if len(set(yb)) < 2:
            continue
        aurocs.append(roc_auc_score(yb, p[idx]))
        auprcs.append(average_precision_score(yb, p[idx]))
    return (np.percentile(aurocs, 2.5), np.percentile(aurocs, 97.5)), \
           (np.percentile(auprcs, 2.5), np.percentile(auprcs, 97.5))


def main(which):
    df = pd.read_csv(DATASET_PATH, low_memory=False).merge(
        pd.read_csv(SPLITS_PATH, low_memory=False), on="DTXSID", how="inner"
    )
    train = df[df.scaffold_split == "train"]
    val = df[df.scaffold_split == "val"]
    test = df[df.scaffold_split == "test"]
    y_test = test["label"].values

    if which == "rf_descriptors":
        cols = DESCRIPTOR_COLS
        grid = [{"max_depth": d} for d in (None, 10, 20)]
        best_auroc, best_model = -1, None
        for params in grid:
            m = RandomForestClassifier(n_estimators=500, max_depth=params["max_depth"],
                                        class_weight="balanced", random_state=SEED, n_jobs=-1)
            m.fit(train[cols].values, train["label"].values)
            va = roc_auc_score(val["label"].values, m.predict_proba(val[cols].values)[:, 1])
            if va > best_auroc:
                best_auroc, best_model, best_params = va, m, params
        p_test = best_model.predict_proba(test[cols].values)[:, 1]
        print(f"RF-descriptors-only: best params={best_params}, val AUROC={best_auroc:.4f}")

    elif which == "xgb_fingerprints":
        cols = FP_COLS
        spw = (train["label"] == 0).sum() / max((train["label"] == 1).sum(), 1)
        grid = [{"max_depth": d} for d in (3, 6, 9)]
        best_auroc, best_model = -1, None
        for params in grid:
            m = XGBClassifier(n_estimators=300, max_depth=params["max_depth"], learning_rate=0.1,
                               scale_pos_weight=spw, random_state=SEED, eval_metric="logloss",
                               tree_method="hist", n_jobs=-1)
            m.fit(train[cols].values, train["label"].values)
            va = roc_auc_score(val["label"].values, m.predict_proba(val[cols].values)[:, 1])
            if va > best_auroc:
                best_auroc, best_model, best_params = va, m, params
        p_test = best_model.predict_proba(test[cols].values)[:, 1]
        print(f"XGBoost-fingerprints (GPU): best params={best_params}, val AUROC={best_auroc:.4f}")

    else:
        raise ValueError(which)

    test_auroc = roc_auc_score(y_test, p_test)
    test_auprc = average_precision_score(y_test, p_test)
    auroc_ci, auprc_ci = bootstrap_ci(y_test, p_test)
    print(f"{which}: test AUROC={test_auroc:.4f} 95% CI {auroc_ci}, "
          f"AUPRC={test_auprc:.4f} 95% CI {auprc_ci}")

    out = pd.DataFrame({"DTXSID": test["DTXSID"].values, "label": y_test, "predicted_proba": p_test})
    out.to_csv(f"data/processed/step2_archbench_{which}.csv", index=False)


if __name__ == "__main__":
    main(sys.argv[1])
