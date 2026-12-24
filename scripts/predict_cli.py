"""MitoTox AI Phase I minimal CLI demo.

Scores one chemical for TOX21_MMP_ratio (mitochondrial membrane potential
disruption) liability using the locked scaffold-split Random Forest, and
reports a referral flag (margin-based) plus a Mondrian conformal prediction
set, matching the exact logic in scripts/30_operating_point_table.py and
scripts/32_conformal_layer.py. Single-phenotype scope only: this is not a
composite mitochondrial-toxicity score.

Usage:
    python3 scripts/predict_cli.py --smiles "c1ccc(O)cc1"
"""
import argparse
import json
import sys
from datetime import datetime, timezone

import joblib
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

MODEL_PATH = "models/scaffold_random_forest.joblib"
THRESHOLDS_PATH = "thresholds_locked.json"
CALIBRATION_POOLS_PATH = "models/conformal_calibration_pools.npz"
FP_BITS = 2048
METALS = {
    "Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba",
    "Al", "Ga", "In", "Sn", "Tl", "Pb", "Bi",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "As", "Sb",
}


def largest_fragment(mol):
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    return max(frags, key=lambda m: m.GetNumHeavyAtoms())


def featurize(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse SMILES: {smiles}")
    mol = largest_fragment(mol)
    Chem.SanitizeMol(mol)
    canonical = Chem.MolToSmiles(mol)

    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=FP_BITS)
    fp_arr = np.zeros(FP_BITS, dtype=int)
    for bit in fp.GetOnBits():
        fp_arr[bit] = 1

    descriptors = [
        Descriptors.MolWt(mol),
        Descriptors.MolLogP(mol),
        Descriptors.TPSA(mol),
        Lipinski.NumHDonors(mol),
        Lipinski.NumHAcceptors(mol),
        Descriptors.NumRotatableBonds(mol),
        rdMolDescriptors.CalcNumAromaticRings(mol),
        mol.GetNumHeavyAtoms(),
        rdMolDescriptors.CalcFractionCSP3(mol),
    ]
    features = np.concatenate([fp_arr, np.array(descriptors)]).reshape(1, -1)

    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    scaffold_smiles = Chem.MolToSmiles(scaffold) if scaffold is not None else ""
    is_acyclic = scaffold_smiles == ""
    contains_metal = any(atom.GetSymbol() in METALS for atom in mol.GetAtoms())

    return features, canonical, is_acyclic, contains_metal


def conformal_set(p, pools, alpha):
    pool0, pool1 = pools["pool0"], pools["pool1"]

    def pvalue(pool, alpha_test):
        n = len(pool)
        idx = np.searchsorted(pool, alpha_test, side="left")
        n_ge = n - idx
        return (n_ge + 1) / (n + 1)

    p1 = pvalue(pool1, 1 - p)
    p0 = pvalue(pool0, p)
    labels = []
    if p0 > alpha:
        labels.append("inactive")
    if p1 > alpha:
        labels.append("active")
    return labels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smiles", required=True, help="Input SMILES string")
    args = parser.parse_args()

    with open(THRESHOLDS_PATH) as f:
        thresholds = json.load(f)

    model = joblib.load(MODEL_PATH)
    pools = np.load(CALIBRATION_POOLS_PATH)

    try:
        features, canonical, is_acyclic, contains_metal = featurize(args.smiles)
    except ValueError as e:
        print(json.dumps({"error": str(e)}), file=sys.stderr)
        sys.exit(1)

    p_active = float(model.predict_proba(features)[0, 1])
    decision_threshold = thresholds["shipped_decision_threshold"]["value"]
    label = "active" if p_active >= decision_threshold else "inactive"

    margin = abs(p_active - 0.5)
    margin_cutoff = thresholds["uncertainty_referral"]["referral_margin_cutoff_80pct_coverage"]
    referred = margin <= margin_cutoff
    referral_reason = (
        f"predicted probability {p_active:.3f} is within {margin_cutoff} of the 0.5 "
        "decision threshold (bottom 20% confidence on the locked test set)"
        if referred else None
    )

    alpha = thresholds["uncertainty_referral"]["conformal_operating_alpha"]
    pred_set = conformal_set(p_active, pools, alpha)

    report = {
        "model_version": thresholds["lock_version"],
        "thresholds_version": thresholds["lock_version"],
        "dtxsid": None,
        "input_smiles": args.smiles,
        "canonical_smiles": canonical,
        "mmp_disruption_probability": round(p_active, 4),
        "prediction_label": label,
        "referral_flag": referred,
        "referral_reason": referral_reason,
        "conformal_prediction_set": pred_set,
        "applicability_domain": {
            "is_acyclic": is_acyclic,
            "contains_metal": contains_metal,
            "max_train_similarity": None,
        },
        "scored_at": datetime.now(timezone.utc).isoformat(),
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
