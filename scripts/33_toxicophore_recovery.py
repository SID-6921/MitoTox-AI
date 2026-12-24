"""Block C (Kolliputi, 2026-12-23): toxicophore recovery.

SHAP (TreeExplainer, interventional mode, same setup as scripts/21) across
the full locked test set, plus a structural/physicochemical screen for known
uncoupler chemistry per Kolliputi's own criteria: a weak-acid protonophore
(estimated pKa ~3-8, logP > 2) or a lipophilic cation (permanent quaternary
charge + logP > 2).

pKa is NOT predicted by a validated tool here - RDKit has no built-in pKa
model. This uses a transparent, documented substituent-counting heuristic
(phenol pKa ~10, lowered ~1.2 per electron-withdrawing ring substituent;
carboxylic acid pKa ~4.2 flat), stated explicitly as an approximation, not a
quantitative pKa prediction, adequate for a structural screen, not a claim
of measured pKa.
"""
import json
import numpy as np
import pandas as pd
import joblib
import shap
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")

SEED = 42
DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
PREDICTIONS_PATH = "data/processed/step2_predictions.csv"
MODEL_PATH = "models/scaffold_random_forest.joblib"
SHAP_SUMMARY_OUT = "data/processed/step2_shap_summary.csv"
TOXICOPHORE_OUT = "data/processed/step2_toxicophore_recovery.csv"
PLOT_OUT = "results/figures/shap_summary_plot.png"

FP_COLS = [f"ecfp4_{i}" for i in range(2048)]
DESCRIPTOR_COLS = [
    "mol_weight", "logp", "tpsa", "hbd", "hba",
    "rotatable_bonds", "aromatic_rings", "heavy_atoms", "fraction_csp3",
]
FEATURE_COLS = FP_COLS + DESCRIPTOR_COLS

PHENOL_SMARTS = Chem.MolFromSmarts("c[OH]")
COOH_SMARTS = Chem.MolFromSmarts("C(=O)[OH]")
QUAT_N_SMARTS = Chem.MolFromSmarts("[N+;H0](-[#6])(-[#6])(-[#6])-[#6]")
QUAT_P_SMARTS = Chem.MolFromSmarts("[P+;H0](-[#6])(-[#6])(-[#6])-[#6]")
# the FCCP/CCCP chemotype: a carbonyl-cyanide phenylhydrazone's N-cyanoimino
# carbamate group, not a phenol or carboxylic acid - missed entirely without
# this pattern. Literature pKa for this class is ~6.1-6.2 (FCCP, CCCP), used
# here as a flat literature-based constant rather than an additive estimate,
# since this is a specific, well-characterized functional class.
CYANOGUANIDINE_SMARTS = Chem.MolFromSmarts("[#7]C(=[#7]C#N)")
CYANOGUANIDINE_PKA = 6.1
EWG_SMARTS = [
    Chem.MolFromSmarts("[Cl,Br,I]"), Chem.MolFromSmarts("[F]"),
    Chem.MolFromSmarts("[N+](=O)[O-]"), Chem.MolFromSmarts("C#N"),
    Chem.MolFromSmarts("C(F)(F)F"),
]


def estimate_pka_and_flags(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"is_phenol": False, "is_cooh": False, "is_cyanoguanidine": False,
                "est_pka": None, "is_quat_cation": False}

    is_phenol = mol.HasSubstructMatch(PHENOL_SMARTS)
    is_cooh = mol.HasSubstructMatch(COOH_SMARTS)
    is_cyanoguanidine = mol.HasSubstructMatch(CYANOGUANIDINE_SMARTS)
    is_quat = mol.HasSubstructMatch(QUAT_N_SMARTS) or mol.HasSubstructMatch(QUAT_P_SMARTS)

    est_pka = None
    if is_cyanoguanidine:
        est_pka = CYANOGUANIDINE_PKA
    elif is_phenol:
        n_ewg = sum(len(mol.GetSubstructMatches(p)) for p in EWG_SMARTS)
        est_pka = max(2.0, 10.0 - 1.2 * n_ewg)
    elif is_cooh:
        est_pka = 4.2

    return {"is_phenol": is_phenol, "is_cooh": is_cooh, "is_cyanoguanidine": is_cyanoguanidine,
            "est_pka": est_pka, "is_quat_cation": is_quat}


def main():
    df = pd.read_csv(DATASET_PATH, low_memory=False).merge(
        pd.read_csv(SPLITS_PATH, low_memory=False), on="DTXSID", how="inner"
    )
    preds = pd.read_csv(PREDICTIONS_PATH, low_memory=False)
    test = df[df.scaffold_split == "test"].merge(
        preds[(preds.regime == "scaffold") & (preds.model == "random_forest") & (preds.split == "test")]
        [["DTXSID", "predicted_proba"]], on="DTXSID"
    )
    train = df[df.scaffold_split == "train"]

    model = joblib.load(MODEL_PATH)
    train_bg = train[FEATURE_COLS].sample(n=100, random_state=SEED).values
    explainer = shap.TreeExplainer(model, data=train_bg, feature_perturbation="interventional")

    X_test = test[FEATURE_COLS].values
    print(f"computing SHAP for the full test set (n={len(test)})...")
    shap_values = explainer.shap_values(X_test)
    sv = shap_values[:, :, 1] if shap_values.ndim == 3 else shap_values[1]

    mean_abs_shap = np.abs(sv).mean(axis=0)
    order = np.argsort(-mean_abs_shap)[:20]
    summary_rows = [{"feature": FEATURE_COLS[i], "mean_abs_shap": float(mean_abs_shap[i])} for i in order]
    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(SHAP_SUMMARY_OUT, index=False)
    print("top 20 features by mean |SHAP|:")
    print(summary_df.to_string(index=False))

    import matplotlib
    matplotlib.use("Agg")
    shap.summary_plot(sv, X_test, feature_names=FEATURE_COLS, max_display=20, show=False)
    import matplotlib.pyplot as plt
    plt.tight_layout()
    plt.savefig(PLOT_OUT, dpi=150)
    plt.close()
    print(f"wrote {PLOT_OUT}")

    # structural/physicochemical uncoupler screen
    flags = test["canonical_smiles"].apply(estimate_pka_and_flags).apply(pd.Series)
    test = pd.concat([test.reset_index(drop=True), flags.reset_index(drop=True)], axis=1)

    test["is_protonophore_candidate"] = (
        test["est_pka"].between(3, 8) & (test["logp"] > 2)
    )
    test["is_lipophilic_cation_candidate"] = test["is_quat_cation"] & (test["logp"] > 2)
    test["is_uncoupler_candidate"] = test["is_protonophore_candidate"] | test["is_lipophilic_cation_candidate"]

    base_rate = test["is_uncoupler_candidate"].mean()
    top50 = test.sort_values("predicted_proba", ascending=False).head(50)
    n_top50_match = int(top50["is_uncoupler_candidate"].sum())

    n_decile = max(int(len(test) * 0.10), 1)
    top_decile = test.sort_values("predicted_proba", ascending=False).head(n_decile)
    decile_rate = top_decile["is_uncoupler_candidate"].mean()

    print(f"\nbase rate of uncoupler-candidate structure across test set (n={len(test)}): {base_rate:.4f}")
    print(f"top 50 predicted actives: {n_top50_match}/50 match uncoupler-candidate criteria ({100*n_top50_match/50:.1f}%)")
    print(f"top decile (n={n_decile}) uncoupler-candidate rate: {decile_rate:.4f} "
          f"({decile_rate/base_rate:.2f}x base rate)" if base_rate > 0 else "base rate is zero")

    out_cols = ["DTXSID", "canonical_smiles", "label", "predicted_proba",
                "est_pka", "logp", "is_phenol", "is_cooh", "is_cyanoguanidine", "is_quat_cation",
                "is_protonophore_candidate", "is_lipophilic_cation_candidate", "is_uncoupler_candidate"]
    test[out_cols].to_csv(TOXICOPHORE_OUT, index=False)
    print(f"wrote {TOXICOPHORE_OUT}")

    print("\ntop 50 predicted actives detail (uncoupler-candidate flag):")
    print(top50[["DTXSID", "predicted_proba", "label", "is_uncoupler_candidate", "is_phenol", "is_cooh", "is_cyanoguanidine", "is_quat_cation", "logp"]].to_string(index=False))


if __name__ == "__main__":
    main()
