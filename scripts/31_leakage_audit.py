"""Block A, item 2 (Kolliputi, 2026-12-23 10:05pm): leakage audit, formerly item 6.

1. No-Bemis-Murcko-scaffold (acyclic) fraction and its split assignment.
2. Max Tanimoto similarity from each scaffold-test compound to its nearest
   scaffold-train compound: full histogram + sensitivity analysis excluding
   test compounds above 0.9 similarity to any train compound.
3. A direct count of likely organometallics (carbon present, so they pass the
   inorganic_no_carbon filter, but a metal atom is also present) in the clean
   modeling population, since scripts/03 has no dedicated rule for these.
"""
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.metrics import roc_auc_score

RDLogger.DisableLog("rdApp.*")

DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
CLEAN_CHEM_PATH = "data/processed/mito_chemicals_clean.csv"
PREDICTIONS_PATH = "data/processed/step2_predictions.csv"

FP_COLS = [f"ecfp4_{i}" for i in range(2048)]

METALS = {
    "Li","Na","K","Rb","Cs","Fr","Be","Mg","Ca","Sr","Ba","Ra",
    "Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd",
    "Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg",
    "Al","Ga","In","Tl","Sn","Pb","Bi","Sb","As","Ge","Si","Se","Te",
}


def murcko_scaffold(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    return Chem.MolToSmiles(scaffold) if scaffold is not None else ""


def tanimoto_nearest_neighbor(query_bits, ref_bits):
    intersection = query_bits @ ref_bits.T
    query_pop = query_bits.sum(axis=1, keepdims=True)
    ref_pop = ref_bits.sum(axis=1, keepdims=True).T
    union = query_pop + ref_pop - intersection
    tanimoto = np.divide(intersection, union, out=np.zeros_like(intersection, dtype=float), where=union > 0)
    return tanimoto.max(axis=1)


def main():
    df = pd.read_csv(DATASET_PATH, low_memory=False).merge(
        pd.read_csv(SPLITS_PATH, low_memory=False), on="DTXSID", how="inner"
    )
    print(f"MMP modeling population: {len(df):,}")

    # 1. acyclic / no-scaffold fraction
    df["_scaffold"] = df["canonical_smiles"].apply(murcko_scaffold)
    df["_acyclic"] = df["_scaffold"] == ""
    n_acyclic = df["_acyclic"].sum()
    print(f"\nacyclic (no Murcko scaffold) chemicals: {n_acyclic} / {len(df)} ({100*n_acyclic/len(df):.2f}%)")
    print("acyclic chemicals by split:")
    print(df[df["_acyclic"]]["scaffold_split"].value_counts().to_dict())
    print("acyclic chemicals by label (active rate among acyclic vs overall):")
    print(f"  acyclic active rate: {df[df['_acyclic']]['label'].mean():.4f} (n={n_acyclic})")
    print(f"  overall active rate: {df['label'].mean():.4f} (n={len(df)})")

    # 2. max-Tanimoto-to-nearest-train-neighbor for test set + sensitivity
    train = df[df.scaffold_split == "train"]
    test = df[df.scaffold_split == "test"]
    train_fp = train[FP_COLS].values.astype(float)
    test_fp = test[FP_COLS].values.astype(float)
    nn_sim = tanimoto_nearest_neighbor(test_fp, train_fp)

    print(f"\nmax-Tanimoto-to-nearest-train-neighbor, test set (n={len(test)}):")
    print(f"  mean={nn_sim.mean():.4f}, median={np.median(nn_sim):.4f}, "
          f"p90={np.percentile(nn_sim,90):.4f}, max={nn_sim.max():.4f}")
    bins = [0, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 1.01]
    hist, _ = np.histogram(nn_sim, bins=bins)
    for i in range(len(bins) - 1):
        print(f"  [{bins[i]:.2f}, {bins[i+1]:.2f}): {hist[i]} ({100*hist[i]/len(test):.1f}%)")

    import joblib
    model = joblib.load("models/scaffold_random_forest.joblib")
    y_test = test["label"].values
    feature_cols = FP_COLS + ["mol_weight", "logp", "tpsa", "hbd", "hba",
                               "rotatable_bonds", "aromatic_rings", "heavy_atoms", "fraction_csp3"]
    p_test = model.predict_proba(test[feature_cols].values)[:, 1]
    auroc_all = roc_auc_score(y_test, p_test)
    print(f"\nlocked test-set AUROC (all {len(test)}): {auroc_all:.4f}")

    for cutoff in [0.9, 0.95]:
        keep = nn_sim <= cutoff
        n_excluded = (~keep).sum()
        auroc_sub = roc_auc_score(y_test[keep], p_test[keep]) if len(set(y_test[keep])) > 1 else float("nan")
        print(f"  excluding >{cutoff} similarity: removes {n_excluded} ({100*n_excluded/len(test):.1f}%), "
              f"AUROC on remaining {keep.sum()} = {auroc_sub:.4f}")

    # 3. organometallic check: carbon present (passes current filter) + a metal atom
    clean = pd.read_csv(CLEAN_CHEM_PATH, low_memory=False)
    n_organometallic = 0
    organometallic_examples = []
    for _, row in clean.iterrows():
        mol = Chem.MolFromSmiles(row["canonical_smiles"])
        if mol is None:
            continue
        symbols = {a.GetSymbol() for a in mol.GetAtoms()}
        if symbols & METALS:
            n_organometallic += 1
            if len(organometallic_examples) < 5:
                organometallic_examples.append((row["DTXSID"], row["canonical_smiles"]))
    print(f"\nlikely organometallics in clean population (has carbon + a metal atom): "
          f"{n_organometallic} / {len(clean)} ({100*n_organometallic/len(clean):.3f}%)")
    print("examples:", organometallic_examples)


if __name__ == "__main__":
    main()
