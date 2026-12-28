"""Kolliputi, round 3 (2026-12-27).

ONE: the Deep-PK comparison must use the actual shipped FIXED band
(|p-0.5| <= 0.082, from thresholds_locked.json / predict_cli.py), not a
quantile re-derived per subset. Applying the same fixed cutoff to both
models' own scores is the correct, product-relevant test. Realized
coverage differs by model since their margin distributions differ.

TWO/THREE: paired bootstrap at the fixed-band operating point, plus a
secondary quantile-matched comparison at 50% coverage (what was
reported before, now clearly labeled as a different, weaker claim),
plus the resolution-floor / power computation Kolliputi asked for.

FIVE: the real measured confusion matrix (not his back-derived pair).
"""
import json
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from sklearn.metrics import confusion_matrix
from statsmodels.stats.power import NormalIndPower
from statsmodels.stats.proportion import proportion_effectsize

RDLogger.DisableLog("rdApp.*")

MARGIN_CUTOFF = 0.082  # the actual shipped fixed band
CLASS_THRESH_OURS = 0.382
CLASS_THRESH_DPK = 0.5


def canon(s):
    m = Chem.MolFromSmiles(s)
    return Chem.MolToSmiles(m) if m is not None else None


def load_662():
    with open("data/raw/deeppk_sr_mmp_results.json") as f:
        raw = f.read()
    data = json.loads(raw)
    if isinstance(data, str):
        data = json.loads(data)
    deeppk = pd.DataFrame([
        {"canonical_smiles": v.get("SMILES"), "sr_mmp_prob": v.get("[Toxicity/SR-MMP] Probability")}
        for v in data.values()
    ])
    df = pd.read_csv("data/processed/step2_mmp_dataset.csv", low_memory=False).merge(
        pd.read_csv("data/processed/step2_splits.csv", low_memory=False), on="DTXSID", how="inner")
    test = df[df.scaffold_split == "test"][["DTXSID", "canonical_smiles", "label"]]
    merged = test.merge(deeppk, on="canonical_smiles", how="inner")
    merged["canon"] = merged.canonical_smiles.apply(canon)
    dpk_train = pd.read_csv("data/raw/deeppk_sr_mmp/sr_mmp_train.csv")
    dpk_val = pd.read_csv("data/raw/deeppk_sr_mmp/sr_mmp_val.csv")
    dpk_train["canon"] = dpk_train.smiles_standarized.apply(canon)
    dpk_val["canon"] = dpk_val.smiles_standarized.apply(canon)
    trainval = set(dpk_train.canon.dropna()) | set(dpk_val.canon.dropna())
    fair = merged[~merged.canon.isin(trainval)].drop_duplicates("canon")
    preds = pd.read_csv("data/processed/step2_predictions.csv", low_memory=False)
    ours = preds[(preds.regime == "scaffold") & (preds.model == "random_forest") & (preds.split == "test")].merge(
        test[["DTXSID", "canonical_smiles"]], on="DTXSID")
    ours["canon"] = ours.canonical_smiles.apply(canon)
    ours = ours.drop_duplicates("canon")
    j = fair.merge(ours[["canon", "predicted_proba"]], on="canon")
    assert len(j) == 662, len(j)
    return j.label.values, j.predicted_proba.values, j.sr_mmp_prob.values


def fixed_band_retained(y, p, class_thresh, margin_cutoff=MARGIN_CUTOFF):
    """Apply the literal shipped rule: refer if |p-0.5|<=cutoff, else retain."""
    margin = np.abs(p - 0.5)
    retain_mask = margin > margin_cutoff
    coverage = retain_mask.mean()
    y_k, p_k = y[retain_mask], p[retain_mask]
    neg = p_k < class_thresh
    FOR = y_k[neg].mean() if neg.sum() > 0 else np.nan
    err = ((p_k >= class_thresh).astype(int) != y_k).mean() if len(y_k) > 0 else np.nan
    return coverage, FOR, err, int(neg.sum()), int(retain_mask.sum())


def quantile_retained(y, p, class_thresh, coverage_pct):
    """Secondary, weaker comparison: force exact coverage via per-population quantile."""
    absmargin = np.abs(p - 0.5)
    order = np.argsort(absmargin)
    n_keep = int(round(len(y) * coverage_pct / 100))
    keep = order[-n_keep:]
    y_k, p_k = y[keep], p[keep]
    neg = p_k < class_thresh
    FOR = y_k[neg].mean() if neg.sum() > 0 else np.nan
    err = ((p_k >= class_thresh).astype(int) != y_k).mean()
    return FOR, err, int(neg.sum()), len(keep)


def main():
    y, p_o, p_d = load_662()
    n = len(y)

    print("=" * 70)
    print("ITEM ONE/TWO: the TRUE fixed-band comparison (|p-0.5| <= 0.082, shipped rule)")
    print("=" * 70)
    cov_o, for_o, err_o, nneg_o, nret_o = fixed_band_retained(y, p_o, CLASS_THRESH_OURS)
    cov_d, for_d, err_d, nneg_d, nret_d = fixed_band_retained(y, p_d, CLASS_THRESH_DPK)
    print(f"Ours:   realized coverage={cov_o:.4f} ({nret_o}/{n}), retained FOR={for_o:.4f} "
          f"(n_neg={nneg_o}), retained err={err_o:.4f}")
    print(f"DeepPK: realized coverage={cov_d:.4f} ({nret_d}/{n}), retained FOR={for_d:.4f} "
          f"(n_neg={nneg_d}), retained err={err_d:.4f}")

    rng = np.random.default_rng(0)
    for_diffs, err_diffs = [], []
    for _ in range(5000):
        idx = rng.integers(0, n, n)
        yb, pob, pdb = y[idx], p_o[idx], p_d[idx]
        _, fo, eo, _, _ = fixed_band_retained(yb, pob, CLASS_THRESH_OURS)
        _, fd, ed, _, _ = fixed_band_retained(yb, pdb, CLASS_THRESH_DPK)
        if not (np.isnan(fo) or np.isnan(fd)):
            for_diffs.append(fo - fd)
            err_diffs.append(eo - ed)
    for_diffs = np.array(for_diffs)
    err_diffs = np.array(err_diffs)
    print(f"\nPaired bootstrap (n_valid={len(for_diffs)}):")
    print(f"  FOR diff (ours-DeepPK): mean={for_diffs.mean():.4f}, "
          f"95% CI [{np.percentile(for_diffs,2.5):.4f}, {np.percentile(for_diffs,97.5):.4f}], "
          f"empirical SE={for_diffs.std(ddof=1):.4f}")
    print(f"  err diff (ours-DeepPK): mean={err_diffs.mean():.4f}, "
          f"95% CI [{np.percentile(err_diffs,2.5):.4f}, {np.percentile(err_diffs,97.5):.4f}]")

    print("\n" + "=" * 70)
    print("Resolution floor at the fixed-band operating point")
    print("=" * 70)
    se_empirical = for_diffs.std(ddof=1)
    analysis = NormalIndPower()
    # min detectable absolute diff at 80% power, alpha=0.05 two-sided, using the EMPIRICAL paired SE directly
    z_alpha = 1.959963984540054
    z_beta = 0.8416212335729143  # 80% power, two-sided
    min_detectable = (z_alpha + z_beta) * se_empirical
    print(f"Empirical bootstrap SE (percentile method, 5000 draws): {se_empirical:.4f}")
    print(f"Minimum detectable |diff| at 80% power, alpha=0.05 two-sided: {min_detectable:.4f}")
    observed_diff = abs(for_diffs.mean())
    print(f"Observed |diff|: {observed_diff:.4f}")
    scale_needed = (min_detectable / observed_diff) ** 2 if observed_diff > 0 else np.inf
    n_needed = int(np.ceil(n * scale_needed))
    print(f"n needed to detect the OBSERVED difference at 80% power "
          f"(SE scales as 1/sqrt(n)): {n_needed} (current n={n}, {scale_needed:.1f}x)")

    print("\n" + "=" * 70)
    print("ITEM TWO (secondary): quantile-matched comparison at 50% coverage")
    print("(NOT the shipped fixed band -- a different, weaker claim: does margin referral")
    print("help in general, re-derived per population, not the single-chemical-scorable rule)")
    print("=" * 70)
    for cov in [80, 50]:
        fo, eo, nno, no = quantile_retained(y, p_o, CLASS_THRESH_OURS, cov)
        fd, ed, nnd, nd = quantile_retained(y, p_d, CLASS_THRESH_DPK, cov)
        print(f"coverage={cov}%: ours FOR={fo:.4f} (n_neg={nno}/{no}), "
              f"DeepPK FOR={fd:.4f} (n_neg={nnd}/{nd})")
    rng2 = np.random.default_rng(1)
    for cov in [80, 50]:
        diffs = []
        for _ in range(5000):
            idx = rng2.integers(0, n, n)
            yb, pob, pdb = y[idx], p_o[idx], p_d[idx]
            fo, _, _, _ = quantile_retained(yb, pob, CLASS_THRESH_OURS, cov)
            fd, _, _, _ = quantile_retained(yb, pdb, CLASS_THRESH_DPK, cov)
            if not (np.isnan(fo) or np.isnan(fd)):
                diffs.append(fo - fd)
        diffs = np.array(diffs)
        print(f"  coverage={cov}%: FOR diff mean={diffs.mean():.4f}, "
              f"95% CI [{np.percentile(diffs,2.5):.4f}, {np.percentile(diffs,97.5):.4f}]")

    print("\n" + "=" * 70)
    print("ITEM FIVE: real measured confusion matrix (not back-derived algebra)")
    print("=" * 70)
    scores = pd.read_csv("data/processed/step2_uncertainty_baseline_scores.csv")
    y_all = scores.label.values
    p_all = scores.predicted_proba.values
    yhat = (p_all >= CLASS_THRESH_OURS).astype(int)
    tn, fp, fn, tp = confusion_matrix(y_all, yhat).ravel()
    sens, spec = tp / (tp + fn), tn / (tn + fp)
    print(f"n={len(y_all)}, prevalence={y_all.mean():.4f}")
    print(f"TP={tp} FP={fp} TN={tn} FN={fn}")
    print(f"Measured sensitivity={sens:.4f}, specificity={spec:.4f}")
    print(f"(Kolliputi's back-derived pair: 0.705, 0.763 -- compare directly)")

    rng3 = np.random.default_rng(2)
    sens_b, spec_b = [], []
    for _ in range(5000):
        idx = rng3.integers(0, len(y_all), len(y_all))
        yb, pb = y_all[idx], p_all[idx]
        yhb = (pb >= CLASS_THRESH_OURS).astype(int)
        tnb, fpb, fnb, tpb = confusion_matrix(yb, yhb, labels=[0, 1]).ravel()
        if (tpb + fnb) > 0:
            sens_b.append(tpb / (tpb + fnb))
        if (tnb + fpb) > 0:
            spec_b.append(tnb / (tnb + fpb))
    sens_b, spec_b = np.array(sens_b), np.array(spec_b)
    print(f"sensitivity 95% CI: [{np.percentile(sens_b,2.5):.4f}, {np.percentile(sens_b,97.5):.4f}]")
    print(f"specificity 95% CI: [{np.percentile(spec_b,2.5):.4f}, {np.percentile(spec_b,97.5):.4f}]")


if __name__ == "__main__":
    main()
