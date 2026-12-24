"""Kolliputi follow-up (2026-12-24 12:12am): QQ/KS conformal check (last one,
stop regardless), Spearman correlation (full n=1091, better-powered estimator
of the same frozen hypothesis), and SHAP feature interpretability summary.
"""
import numpy as np
import pandas as pd
import joblib
from scipy.stats import ks_2samp, spearmanr

SEED = 42
RNG = np.random.default_rng(SEED)
N_BOOT = 2000

DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
MODEL_PATH = "models/scaffold_random_forest.joblib"
CURATED_PATH = "data/processed/step2_toxicophore_curated.csv"

FP_COLS = [f"ecfp4_{i}" for i in range(2048)]
DESCRIPTOR_COLS = ["mol_weight", "logp", "tpsa", "hbd", "hba",
                    "rotatable_bonds", "aromatic_rings", "heavy_atoms", "fraction_csp3"]
FEATURE_COLS = FP_COLS + DESCRIPTOR_COLS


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

    alpha_val = np.where(y_val == 1, 1 - p_val, p_val)
    alpha_test = np.where(y_test == 1, 1 - p_test, p_test)

    print("=== QQ / KS: nonconformity score distributions, calibration (val) vs test ===")
    for cls in [0, 1]:
        a_val = alpha_val[y_val == cls]
        a_test = alpha_test[y_test == cls]
        ks_stat, ks_p = ks_2samp(a_val, a_test)
        qs = [5, 25, 50, 75, 95]
        qv = np.percentile(a_val, qs)
        qt = np.percentile(a_test, qs)
        print(f"class {cls}: n_val={len(a_val)}, n_test={len(a_test)}, KS stat={ks_stat:.4f}, p={ks_p:.4f}")
        for q, v_, t_ in zip(qs, qv, qt):
            print(f"  percentile {q}: val={v_:.4f}  test={t_:.4f}  diff={t_-v_:+.4f}")

    print("\n=== Spearman correlation: predicted_proba vs similarity-to-reference, full test set ===")
    curated = pd.read_csv(CURATED_PATH, low_memory=False)
    rho, pval = spearmanr(curated["predicted_proba"], curated["max_sim_to_reference"])
    print(f"n={len(curated)}, Spearman rho={rho:.4f}, p={pval:.2e}")

    boot_rhos = []
    n = len(curated)
    x = curated["predicted_proba"].values
    z = curated["max_sim_to_reference"].values
    for _ in range(N_BOOT):
        idx = RNG.integers(0, n, size=n)
        r, _ = spearmanr(x[idx], z[idx])
        boot_rhos.append(r)
    ci_low, ci_high = np.percentile(boot_rhos, 2.5), np.percentile(boot_rhos, 97.5)
    print(f"bootstrap 95% CI (2000 resamples, seed 42): ({ci_low:.4f}, {ci_high:.4f})")

    print("\n=== SHAP feature interpretability: descriptor-level features only ===")
    shap_summary = pd.read_csv("data/processed/step2_shap_summary.csv")
    descriptor_rows = shap_summary[shap_summary.feature.isin(DESCRIPTOR_COLS)]
    print(descriptor_rows.to_string(index=False))
    print("\ntop ECFP4 bit features (need substructure identification):")
    ecfp_rows = shap_summary[shap_summary.feature.str.startswith("ecfp4_")]
    print(ecfp_rows.to_string(index=False))


if __name__ == "__main__":
    main()
