"""Priority 1, item 1 (Kolliputi, 2026-12-23): cytotoxicity specificity test.

Train a real classifier for a Tox21 viability/cytotoxicity endpoint
(oxstress_are_ks_luc_viability, aeid 3325 - a Tox21 qHTS burst/viability
counter-screen), on the identical featurization and the identical scaffold
partition already locked for the MMP endpoint (data/processed/step2_splits.csv),
restricted to the chemicals that have both an MMP label and a cytotoxicity
label. This replaces the earlier sub-threshold-filtering sensitivity check
(scripts/11), which only dropped confounded actives from the test set rather
than directly testing whether MMP predictions separate from general
cytotoxicity.

Deliverables, per the task email:
  1. AUROC/AUPRC for the cytotoxicity model on its own task.
  2. Each model cross-applied to the other model's labels (MMP model's
     probabilities scored against true cytotox labels, and vice versa).
  3. Per-compound scatter: MMP probability vs cytotox probability on the
     held-out joint-test set, colored by true MMP class.
  4. MMP performance restricted to the cytotoxicity-negative subset.

Acceptance: MMP AUROC within cytotoxicity-negative chemicals >= 0.72.
"""
import json
import joblib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from xgboost import XGBClassifier

SEED = 42
MODELING_TABLE_PATH = "data/processed/mito_modeling_table.csv"
FINGERPRINTS_PATH = "data/processed/mito_chemicals_fingerprints.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
MMP_DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
MMP_PREDICTIONS_PATH = "data/processed/step2_predictions.csv"

CYTOTOX_LABEL_COL = "oxstress_are_ks_luc_viability"
CYTOTOX_LABEL_NAME = "TOX21_ARE_KS_LUC_Agonist_viability (aeid 3325)"

OUT_DATASET_PATH = "data/processed/step2_cytotox_model_dataset.csv"
OUT_RESULTS_PATH = "data/processed/step2_cytotox_specificity_results.csv"
OUT_SCATTER_DATA_PATH = "data/processed/step2_cytotox_specificity_scatter.csv"
OUT_SCATTER_PLOT_PATH = "results/figures/cytotox_specificity_scatter.png"
MODEL_OUT_PATH = "models/scaffold_cytotox_random_forest.joblib"

FP_COLS = [f"ecfp4_{i}" for i in range(2048)]
DESCRIPTOR_COLS = [
    "mol_weight", "logp", "tpsa", "hbd", "hba",
    "rotatable_bonds", "aromatic_rings", "heavy_atoms", "fraction_csp3",
]
FEATURE_COLS = FP_COLS + DESCRIPTOR_COLS

LR_GRID = [{"C": c} for c in (0.01, 0.1, 1.0, 10.0)]
RF_GRID = [{"max_depth": d} for d in (None, 10, 20)]
XGB_GRID = [{"max_depth": d} for d in (3, 6, 9)]


def make_lr(params):
    return Pipeline([
        ("scale", StandardScaler()),
        ("clf", LogisticRegression(C=params["C"], class_weight="balanced", max_iter=2000, random_state=SEED)),
    ])


def make_rf(params):
    return RandomForestClassifier(
        n_estimators=500, max_depth=params["max_depth"], class_weight="balanced",
        random_state=SEED, n_jobs=-1,
    )


def make_xgb(params, scale_pos_weight):
    return XGBClassifier(
        n_estimators=300, max_depth=params["max_depth"], learning_rate=0.1,
        scale_pos_weight=scale_pos_weight, random_state=SEED, eval_metric="logloss", n_jobs=-1,
    )


MODEL_SPECS = {
    "logistic_regression": (make_lr, LR_GRID),
    "random_forest": (make_rf, RF_GRID),
    "xgboost": (make_xgb, XGB_GRID),
}


def fit_and_select(model_name, factory, grid, X_train, y_train, X_val, y_val):
    best_model, best_auroc, best_params = None, -1, None
    for params in grid:
        if model_name == "xgboost":
            spw = (y_train == 0).sum() / max((y_train == 1).sum(), 1)
            model = factory(params, spw)
        else:
            model = factory(params)
        model.fit(X_train, y_train)
        val_pred = model.predict_proba(X_val)[:, 1]
        auroc = roc_auc_score(y_val, val_pred)
        if auroc > best_auroc:
            best_model, best_auroc, best_params = model, auroc, params
    return best_model, best_params, best_auroc


def build_dataset():
    modeling = pd.read_csv(MODELING_TABLE_PATH, low_memory=False)
    fps = pd.read_csv(FINGERPRINTS_PATH, low_memory=False)
    splits = pd.read_csv(SPLITS_PATH, low_memory=False)
    mmp_ids = set(splits["DTXSID"])

    cytotox_labeled = modeling[modeling[CYTOTOX_LABEL_COL].notna()].copy()
    joint = cytotox_labeled[cytotox_labeled["DTXSID"].isin(mmp_ids)].copy()
    print(f"cytotoxicity-labeled chemicals ({CYTOTOX_LABEL_NAME}): {len(cytotox_labeled):,}")
    print(f"overlap with the locked MMP scaffold-split population: {len(joint):,}")

    keep_cols = ["DTXSID", "canonical_smiles", CYTOTOX_LABEL_COL] + DESCRIPTOR_COLS
    dataset = joint[keep_cols].merge(fps, on="DTXSID", how="inner")
    assert len(dataset) == len(joint), "lost rows joining to fingerprints"
    dataset = dataset.rename(columns={CYTOTOX_LABEL_COL: "label"})

    # reuse the already-locked MMP scaffold/random split assignment verbatim -
    # no new split is computed here, per the "identical scaffold split" instruction
    dataset = dataset.merge(splits, on="DTXSID", how="inner")
    assert len(dataset) == len(joint), "split merge dropped rows unexpectedly"

    n_train = (dataset.scaffold_split == "train").sum()
    n_val = (dataset.scaffold_split == "val").sum()
    n_test = (dataset.scaffold_split == "test").sum()
    print(f"joint dataset scaffold-split sizes: train={n_train:,} val={n_val:,} test={n_test:,}")
    print(f"cytotoxicity label balance (joint pop): {dataset['label'].value_counts().to_dict()}")

    dataset.to_csv(OUT_DATASET_PATH, index=False)
    return dataset


def train_cytotox_model(dataset):
    train = dataset[dataset.scaffold_split == "train"]
    val = dataset[dataset.scaffold_split == "val"]
    test = dataset[dataset.scaffold_split == "test"]

    X_train, y_train = train[FEATURE_COLS].values, train["label"].values
    X_val, y_val = val[FEATURE_COLS].values, val["label"].values
    X_test, y_test = test[FEATURE_COLS].values, test["label"].values

    best_overall = None
    for model_name, (factory, grid) in MODEL_SPECS.items():
        model, params, val_auroc = fit_and_select(model_name, factory, grid, X_train, y_train, X_val, y_val)
        test_proba = model.predict_proba(X_test)[:, 1]
        test_auroc = roc_auc_score(y_test, test_proba)
        test_auprc = average_precision_score(y_test, test_proba)
        print(f"[cytotox model] {model_name}: params={params} val_AUROC={val_auroc:.3f} "
              f"test_AUROC={test_auroc:.3f} test_AUPRC={test_auprc:.3f}")
        if best_overall is None or val_auroc > best_overall["val_auroc"]:
            best_overall = {
                "model_name": model_name, "model": model, "params": params,
                "val_auroc": val_auroc, "test_auroc": test_auroc, "test_auprc": test_auprc,
            }

    print("selected cytotox model (by val AUROC): " + best_overall["model_name"])
    joblib.dump(best_overall["model"], MODEL_OUT_PATH)
    return best_overall, test


def main():
    dataset = build_dataset()
    best, cytotox_test = train_cytotox_model(dataset)

    mmp_model = joblib.load("models/scaffold_random_forest.joblib")
    mmp_preds = pd.read_csv(MMP_PREDICTIONS_PATH, low_memory=False)
    mmp_dataset = pd.read_csv(MMP_DATASET_PATH, low_memory=False)

    # joint test set: chemicals in scaffold-test for BOTH endpoints (same split
    # assignment, so this is just cytotox_test filtered to also have an MMP label)
    mmp_test_ids = set(
        mmp_preds[(mmp_preds.regime == "scaffold") & (mmp_preds.model == "random_forest")
                  & (mmp_preds.split == "test")]["DTXSID"]
    )
    joint_test = cytotox_test[cytotox_test.DTXSID.isin(mmp_test_ids)].copy()
    print(f"joint scaffold-test population (both MMP and cytotox labels): {len(joint_test):,} "
          f"of {cytotox_test.shape[0]:,} cytotox-test / {len(mmp_test_ids):,} MMP-test")

    X_joint = joint_test[FEATURE_COLS].values
    cytotox_proba = best["model"].predict_proba(X_joint)[:, 1]

    mmp_true_lookup = mmp_dataset.set_index("DTXSID")["label"]
    mmp_proba_lookup = (
        mmp_preds[(mmp_preds.regime == "scaffold") & (mmp_preds.model == "random_forest")
                  & (mmp_preds.split == "test")]
        .set_index("DTXSID")["predicted_proba"]
    )
    joint_test["mmp_true"] = joint_test["DTXSID"].map(mmp_true_lookup)
    joint_test["mmp_proba"] = joint_test["DTXSID"].map(mmp_proba_lookup)
    joint_test["cytotox_proba"] = cytotox_proba
    assert joint_test["mmp_true"].notna().all() and joint_test["mmp_proba"].notna().all()

    results = []

    results.append({
        "analysis": "cytotox_model_own_task", "model": best["model_name"],
        "n": len(cytotox_test), "auroc": best["test_auroc"], "auprc": best["test_auprc"],
    })

    cross_mmp_on_cytotox_auroc = roc_auc_score(joint_test["label"], joint_test["mmp_proba"])
    cross_mmp_on_cytotox_auprc = average_precision_score(joint_test["label"], joint_test["mmp_proba"])
    cross_cytotox_on_mmp_auroc = roc_auc_score(joint_test["mmp_true"], joint_test["cytotox_proba"])
    cross_cytotox_on_mmp_auprc = average_precision_score(joint_test["mmp_true"], joint_test["cytotox_proba"])
    results.append({
        "analysis": "mmp_model_scored_against_true_cytotox_label", "model": "scaffold_random_forest (MMP)",
        "n": len(joint_test), "auroc": cross_mmp_on_cytotox_auroc, "auprc": cross_mmp_on_cytotox_auprc,
    })
    results.append({
        "analysis": "cytotox_model_scored_against_true_mmp_label", "model": best["model_name"] + " (cytotox)",
        "n": len(joint_test), "auroc": cross_cytotox_on_mmp_auroc, "auprc": cross_cytotox_on_mmp_auprc,
    })

    neg = joint_test[joint_test["label"] == 0]
    mmp_auroc_within_cytotox_negative = roc_auc_score(neg["mmp_true"], neg["mmp_proba"])
    mmp_auprc_within_cytotox_negative = average_precision_score(neg["mmp_true"], neg["mmp_proba"])
    results.append({
        "analysis": "mmp_auroc_within_cytotoxicity_negative_subset", "model": "scaffold_random_forest (MMP)",
        "n": len(neg), "auroc": mmp_auroc_within_cytotox_negative, "auprc": mmp_auprc_within_cytotox_negative,
    })

    mmp_auroc_joint_overall = roc_auc_score(joint_test["mmp_true"], joint_test["mmp_proba"])
    results.append({
        "analysis": "mmp_auroc_joint_population_overall", "model": "scaffold_random_forest (MMP)",
        "n": len(joint_test), "auroc": mmp_auroc_joint_overall,
        "auprc": average_precision_score(joint_test["mmp_true"], joint_test["mmp_proba"]),
    })

    results_df = pd.DataFrame(results)
    results_df.to_csv(OUT_RESULTS_PATH, index=False)
    print(results_df.to_string(index=False))

    acceptance_pass = mmp_auroc_within_cytotox_negative >= 0.72
    verdict = "PASS" if acceptance_pass else "FAIL"
    print("\nACCEPTANCE (MMP AUROC within cytotox-negative >= 0.72): "
          + format(mmp_auroc_within_cytotox_negative, ".3f") + " -> " + verdict)

    scatter_cols = ["DTXSID", "mmp_true", "mmp_proba", "label", "cytotox_proba"]
    joint_test[scatter_cols].rename(columns={"label": "cytotox_true"}).to_csv(OUT_SCATTER_DATA_PATH, index=False)

    fig, ax = plt.subplots(figsize=(6, 6))
    for cls, color, name in [(0, "#4C72B0", "MMP inactive"), (1, "#C44E52", "MMP active")]:
        sub = joint_test[joint_test["mmp_true"] == cls]
        ax.scatter(sub["mmp_proba"], sub["cytotox_proba"], s=14, alpha=0.6, color=color, label=name)
    ax.set_xlabel("MMP predicted probability")
    ax.set_ylabel("Cytotoxicity predicted probability")
    ax.set_title("MMP vs cytotoxicity probability, held-out joint test set")
    ax.legend()
    ax.plot([0, 1], [0, 1], linestyle="--", color="gray", linewidth=1, alpha=0.5)
    fig.tight_layout()
    fig.savefig(OUT_SCATTER_PLOT_PATH, dpi=150)
    print("wrote " + OUT_SCATTER_PLOT_PATH + ", " + OUT_SCATTER_DATA_PATH + ", "
          + OUT_RESULTS_PATH + ", " + OUT_DATASET_PATH)


if __name__ == "__main__":
    main()
