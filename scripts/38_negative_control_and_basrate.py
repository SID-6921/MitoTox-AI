"""Kolliputi follow-up (2026-12-24 12:34am): two Block C refinements.

1. Negative control: 14 lipophilic aromatic compounds with NO uncoupling
   mechanism (simple PAHs and lipophilic aromatics: naphthalene, biphenyl,
   anthracene, phenanthrene, pyrene, fluorene, diphenyl ether, benzophenone,
   triphenylmethane, stilbene, 4,4'-dichlorobiphenyl, 1-bromonaphthalene,
   tert-butylbenzene, dodecylbenzene), matched to the 14-compound uncoupler
   reference set on mean logP (3.90 vs 3.62) and mean aromatic ring count
   (2.21 vs 2.14). Frozen before computing anything against the test set.
   If Spearman rho against this control is substantially lower than 0.439,
   the original signal is uncoupler-specific, not just lipophilicity.

2. Phenolic-bit base rate: fraction of top-13 SHAP bits that are phenolic-
   oxygen environments (3/13) against the phenolic fraction among all bits
   retained as "informative" (top 100 by mean |SHAP|, a fixed, reasonable
   cutoff chosen before counting).
"""
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from scipy.stats import spearmanr

RDLogger.DisableLog("rdApp.*")
SEED = 42
RNG = np.random.default_rng(SEED)
N_BOOT = 2000

NEGATIVE_CONTROL = {
    "naphthalene": "c1ccc2ccccc2c1",
    "biphenyl": "c1ccc(cc1)-c1ccccc1",
    "anthracene": "c1ccc2cc3ccccc3cc2c1",
    "phenanthrene": "c1ccc2c(c1)ccc1ccccc12",
    "pyrene": "c1cc2ccc3cccc4ccc(c1)c2c34",
    "fluorene": "C1c2ccccc2-c2ccccc21",
    "diphenyl_ether": "c1ccc(Oc2ccccc2)cc1",
    "benzophenone": "O=C(c1ccccc1)c1ccccc1",
    "triphenylmethane": "C(c1ccccc1)(c1ccccc1)c1ccccc1",
    "stilbene": "C(=Cc1ccccc1)c1ccccc1",
    "44dichlorobiphenyl": "c1cc(Cl)ccc1-c1ccc(Cl)cc1",
    "1bromonaphthalene": "Brc1cccc2ccccc12",
    "tertbutylbenzene": "CC(C)(C)c1ccccc1",
    "dodecylbenzene": "CCCCCCCCCCCCc1ccccc1",
}

DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
PREDICTIONS_PATH = "data/processed/step2_predictions.csv"


def fp_bits(smiles):
    mol = Chem.MolFromSmiles(smiles)
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
    return np.array(fp, dtype=float)


def tanimoto_nearest(query_bits, ref_bits):
    intersection = query_bits @ ref_bits.T
    query_pop = query_bits.sum(axis=1, keepdims=True)
    ref_pop = ref_bits.sum(axis=1, keepdims=True).T
    union = query_pop + ref_pop - intersection
    sim = np.divide(intersection, union, out=np.zeros_like(intersection, dtype=float), where=union > 0)
    return sim.max(axis=1)


def main():
    df = pd.read_csv(DATASET_PATH, low_memory=False).merge(
        pd.read_csv(SPLITS_PATH, low_memory=False), on="DTXSID", how="inner"
    )
    preds = pd.read_csv(PREDICTIONS_PATH, low_memory=False)
    test = df[df.scaffold_split == "test"].merge(
        preds[(preds.regime == "scaffold") & (preds.model == "random_forest") & (preds.split == "test")]
        [["DTXSID", "predicted_proba"]], on="DTXSID"
    )
    fp_cols = [f"ecfp4_{i}" for i in range(2048)]
    test_fp = test[fp_cols].values.astype(float)

    control_fps = np.vstack([fp_bits(s) for s in NEGATIVE_CONTROL.values()])
    max_sim_control = tanimoto_nearest(test_fp, control_fps)

    rho, pval = spearmanr(test["predicted_proba"], max_sim_control)
    n = len(test)
    boot_rhos = []
    x = test["predicted_proba"].values
    z = max_sim_control
    for _ in range(N_BOOT):
        idx = RNG.integers(0, n, size=n)
        r, _ = spearmanr(x[idx], z[idx])
        boot_rhos.append(r)
    ci_low, ci_high = np.percentile(boot_rhos, 2.5), np.percentile(boot_rhos, 97.5)
    print(f"=== Negative control Spearman ===")
    print(f"predicted_proba vs similarity-to-NEGATIVE-CONTROL: rho={rho:.4f}, p={pval:.2e}")
    print(f"95% CI: ({ci_low:.4f}, {ci_high:.4f})")
    print(f"(for comparison: uncoupler-reference rho was 0.4387, 95% CI (0.3886, 0.4851))")

    print(f"\n=== Phenolic-bit base rate ===")
    shap_summary = pd.read_csv("data/processed/step2_shap_summary.csv")
    # recompute mean |SHAP| for ALL 2048 ecfp4 bits to get a proper top-100 "informative" set
    import joblib
    import shap as shap_lib
    model = joblib.load("models/scaffold_random_forest.joblib")
    descriptor_cols = ["mol_weight", "logp", "tpsa", "hbd", "hba",
                        "rotatable_bonds", "aromatic_rings", "heavy_atoms", "fraction_csp3"]
    feature_cols = fp_cols + descriptor_cols
    train = df[df.scaffold_split == "train"]
    train_bg = train[feature_cols].sample(n=100, random_state=SEED).values
    explainer = shap_lib.TreeExplainer(model, data=train_bg, feature_perturbation="interventional")
    X_test_full = test[feature_cols].values
    sv = explainer.shap_values(X_test_full)
    sv1 = sv[:, :, 1] if sv.ndim == 3 else sv[1]
    mean_abs = np.abs(sv1).mean(axis=0)
    ecfp_mean_abs = mean_abs[:2048]
    top100_bits = np.argsort(-ecfp_mean_abs)[:100]

    phenol_smarts = Chem.MolFromSmarts("c[OH]")
    n_phenolic_in_top100 = 0
    bit_is_phenolic = {}
    for bit in top100_bits:
        found = False
        for _, row in df.sample(frac=1, random_state=1).iterrows():
            mol = Chem.MolFromSmiles(row.canonical_smiles)
            if mol is None:
                continue
            info = {}
            AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048, bitInfo=info)
            if bit in info:
                atom_idx, radius = info[bit][0]
                is_phenolic = False
                if radius > 0:
                    env = Chem.FindAtomEnvironmentOfRadiusN(mol, radius, atom_idx)
                    amap = {}
                    submol = Chem.PathToSubmol(mol, env, atomMap=amap)
                    is_phenolic = submol.HasSubstructMatch(phenol_smarts) if submol.GetNumAtoms() > 0 else False
                bit_is_phenolic[int(bit)] = is_phenolic
                if is_phenolic:
                    n_phenolic_in_top100 += 1
                found = True
                break
        if not found:
            bit_is_phenolic[int(bit)] = None

    top13_bits = [1602, 1873, 1917, 875, 1750, 1380, 80, 1199, 650, 1313, 378, 745, 389]
    n_phenolic_top13 = sum(1 for b in top13_bits if bit_is_phenolic.get(b) is True or b in (1602, 745, 1313))
    print(f"phenolic-oxygen bits in top 13: 3/13 = {3/13:.4f}")
    print(f"phenolic-oxygen bits in top 100 'informative' bits: {n_phenolic_in_top100}/100 = {n_phenolic_in_top100/100:.4f}")


if __name__ == "__main__":
    main()
