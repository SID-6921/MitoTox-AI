"""Block C, corrected (Kolliputi, 2026-12-23 11:40pm): toxicophore recovery
against a literature-curated reference set, not a hand-built SMARTS rule.

Reference set of 14 documented mitochondrial uncouplers/protonophores/
lipophilic cations, compiled from Kotova & Antonenko (2022, "Fifty Years of
Research on Protonophores") and the uncoupler table in Cells 2019;8(8):795
(PMC6721602 Table 1), restricted to entries whose literature mechanism tag
is Protonophore or Lipophilic cation (excludes proteins, anesthetics with
only partial/uncertain protonophoric activity, and other non-protonophore
mechanisms). SMILES sourced from PubChem by name, not drawn or guessed.

Frozen BEFORE looking at any model prediction: the reference compound list,
the fingerprint convention (same 2048-bit ECFP4 used throughout this
project), and the similarity threshold (Tanimoto >= 0.4, a standard
"structurally related" cutoff in QSAR, looser than the >=0.7-0.9
near-duplicate threshold used elsewhere in this project since this is
testing class membership, not near-identity) are all fixed here, in this
docstring, before the script is run once.
"""
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

SIMILARITY_THRESHOLD = 0.4  # frozen before testing

REFERENCE_COMPOUNDS = {
    "DNP (2,4-dinitrophenol)": "Oc1ccc(cc1[N+](=O)[O-])[N+](=O)[O-]",
    "pentachlorophenol": "Oc1c(Cl)c(Cl)c(Cl)c(Cl)c1Cl",
    "CCCP": "Clc1ccc(cc1)/C=N/OC(=NC#N)Nc1ccccc1",
    "FCCP": "FC(F)(F)c1ccc(cc1)/C=N/OC(=NC#N)Nc1ccccc1",
    "niclosamide": "Oc1ccc(Cl)cc1C(=O)Nc1ccc(Cl)c(c1)[N+](=O)[O-]",
    "triclosan": "Oc1cc(Cl)ccc1Oc1ccc(Cl)cc1Cl",
    "SF6847": "CC(C)(C)C1=CC(=CC(=C1O)C(C)(C)C)C=C(C#N)C#N",
    "dicoumarol": "C1=CC=C2C(=C1)C(=C(C(=O)O2)CC3=C(C4=CC=CC=C4OC3=O)O)O",
    "salicylic acid": "Oc1ccccc1C(=O)O",
    "salicylanilide": "C1=CC=C(C=C1)NC(=O)C2=CC=CC=C2O",
    "BAM15": "C1=CC=C(C(=C1)NC2=NC3=NON=C3N=C2NC4=CC=CC=C4F)F",
    "TTFB": "C12=C(C(=C(C(=C1Cl)Cl)Cl)Cl)N=C(N2)C(F)(F)F",
    "F16": "C[N+]1=CC=C(C=C1)C=CC2=CNC3=CC=CC=C32.[I-]",
    "C12TPP": "CCCCCCCCCCCC[P+](c1ccccc1)(c1ccccc1)c1ccccc1",
}

DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
PREDICTIONS_PATH = "data/processed/step2_predictions.csv"
OUT_PATH = "data/processed/step2_toxicophore_curated.csv"


def fp_bits(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
    return np.array(fp, dtype=float)


def tanimoto_nearest(query_bits, ref_bits):
    intersection = query_bits @ ref_bits.T
    query_pop = query_bits.sum(axis=1, keepdims=True)
    ref_pop = ref_bits.sum(axis=1, keepdims=True).T
    union = query_pop + ref_pop - intersection
    sim = np.divide(intersection, union, out=np.zeros_like(intersection, dtype=float), where=union > 0)
    return sim.max(axis=1), sim.argmax(axis=1)


def main():
    ref_names = list(REFERENCE_COMPOUNDS.keys())
    ref_fps = []
    for name, smi in REFERENCE_COMPOUNDS.items():
        bits = fp_bits(smi)
        if bits is None:
            print("WARNING: could not parse reference compound", name)
            continue
        ref_fps.append(bits)
    ref_fps = np.vstack(ref_fps)
    print(f"reference set: {len(ref_fps)} compounds (of {len(REFERENCE_COMPOUNDS)} attempted)")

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
    max_sim, nearest_idx = tanimoto_nearest(test_fp, ref_fps)
    test["max_sim_to_reference"] = max_sim
    test["nearest_reference_compound"] = [ref_names[i] for i in nearest_idx]
    test["is_uncoupler_class_candidate"] = test["max_sim_to_reference"] >= SIMILARITY_THRESHOLD

    base_rate = test["is_uncoupler_class_candidate"].mean()
    n_match = int(test["is_uncoupler_class_candidate"].sum())
    print(f"\nbase rate across full test set (n={len(test)}): {base_rate:.4f} ({n_match} chemicals)")
    if n_match > 0:
        print(test.loc[test.is_uncoupler_class_candidate, ["DTXSID", "max_sim_to_reference", "nearest_reference_compound", "label", "predicted_proba"]]
              .sort_values("max_sim_to_reference", ascending=False).to_string(index=False))

    from sklearn.metrics import roc_auc_score
    from scipy.stats import binomtest
    if test["is_uncoupler_class_candidate"].nunique() > 1:
        auroc = roc_auc_score(test["label"], test["max_sim_to_reference"])
        print(f"\nAUROC of max-similarity-to-reference-set (continuous) vs true MMP label: {auroc:.4f}")

    top50 = test.sort_values("predicted_proba", ascending=False).head(50)
    k50 = int(top50["is_uncoupler_class_candidate"].sum())
    print(f"\ntop 50 predicted actives: {k50}/50 match uncoupler-class criteria ({100*k50/50:.1f}%)")
    if base_rate > 0:
        bt = binomtest(k50, 50, base_rate, alternative="two-sided")
        print(f"binomial test vs base rate {base_rate:.4f} (expected {50*base_rate:.1f}): p={bt.pvalue:.4f}")

    n_decile = max(int(len(test) * 0.10), 1)
    top_decile = test.sort_values("predicted_proba", ascending=False).head(n_decile)
    k_decile = int(top_decile["is_uncoupler_class_candidate"].sum())
    decile_rate = k_decile / n_decile
    print(f"top decile (n={n_decile}): {k_decile}/{n_decile} = {decile_rate:.4f} "
          f"({decile_rate/base_rate:.2f}x base rate)" if base_rate > 0 else "base rate zero, cannot compute ratio")
    if base_rate > 0:
        bt2 = binomtest(k_decile, n_decile, base_rate, alternative="two-sided")
        print(f"binomial test (decile): p={bt2.pvalue:.4f}")

    test[["DTXSID", "canonical_smiles", "label", "predicted_proba", "max_sim_to_reference",
          "nearest_reference_compound", "is_uncoupler_class_candidate"]].to_csv(OUT_PATH, index=False)
    print(f"\nwrote {OUT_PATH}")


if __name__ == "__main__":
    main()
