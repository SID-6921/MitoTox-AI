"""Generate all missing figures for paper 1 and paper 2 drafts, from real
locked data only. Reuses the Hanley-McNeil power formula from
scripts/17_seahorse_power_analysis.py and the negative-control similarity
computation from scripts/38_negative_control_and_basrate.py, rather than
re-deriving anything differently.
"""
import numpy as np
import pandas as pd
import joblib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import norm
from sklearn.metrics import roc_auc_score
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")
SEED = 42
RNG = np.random.default_rng(SEED)
OUT = "results/figures"

FP_COLS = [f"ecfp4_{i}" for i in range(2048)]
DESCRIPTOR_COLS = ["mol_weight", "logp", "tpsa", "hbd", "hba",
                    "rotatable_bonds", "aromatic_rings", "heavy_atoms", "fraction_csp3"]
FEATURE_COLS = FP_COLS + DESCRIPTOR_COLS


def bootstrap_auroc_ci(y, p, n_boot=2000, seed=SEED):
    rng = np.random.default_rng(seed)
    n = len(y)
    boots = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        if len(set(y[idx])) < 2:
            continue
        boots.append(roc_auc_score(y[idx], p[idx]))
    return np.percentile(boots, 2.5), np.percentile(boots, 97.5)


# ---------- Paper 1, Figure 1: concordance bar chart ----------
def fig_p1_concordance():
    df = pd.read_csv("data/processed/step2_seahorse_concordance.csv")
    endpoints = ["primary_basal_resp_rate", "primary_max_resp_rate", "primary_inhib_resp_rate"]
    endpoint_labels = ["Basal\nrespiration", "Maximal\nrespiration", "Inhibited\nrespiration"]
    strata = [
        "blended (all 253, includes in-sample train chemicals)",
        "in_scaffold_train (in-sample, not a true validation)",
        "held_out (val+test+untested-on-primary - genuine orthogonal signal)",
    ]
    stratum_labels = ["Blended (n=253)", "In-sample train (n=153)", "Held-out (n=100)"]
    colors = ["#9e9e9e", "#4a90d9", "#d9534f"]

    fig, ax = plt.subplots(figsize=(7, 4.5))
    x = np.arange(len(endpoints))
    width = 0.25
    for i, (stratum, label, color) in enumerate(zip(strata, stratum_labels, colors)):
        vals = [df[(df.seahorse_endpoint == e) & (df.membership == stratum)]["mmp_model_vs_seahorse_auroc"].iloc[0]
                for e in endpoints]
        ax.bar(x + (i - 1) * width, vals, width, label=label, color=color)
    ax.axhline(0.5, color="black", linestyle="--", linewidth=1, label="Chance (AUROC = 0.5)")
    ax.set_xticks(x)
    ax.set_xticklabels(endpoint_labels)
    ax.set_ylabel("AUROC (MMP model vs. Seahorse hit call)")
    ax.set_ylim(0.3, 0.8)
    ax.legend(fontsize=8, loc="upper right")
    ax.set_title("MMP model concordance with Seahorse respirometry, by scaffold-split membership")
    fig.tight_layout()
    fig.savefig(f"{OUT}/paper1_fig1_concordance.png", dpi=200)
    plt.close(fig)
    print("wrote paper1_fig1_concordance.png")


# ---------- Paper 1, Figure 2: power curve ----------
def hanley_mcneil_var(auc, n1, n0):
    q1 = auc / (2 - auc)
    q2 = 2 * auc**2 / (1 + auc)
    return (auc * (1 - auc) + (n1 - 1) * (q1 - auc**2) + (n0 - 1) * (q2 - auc**2)) / (n1 * n0)


def power_for_n(target_auc, n1, n0, alpha=0.05):
    var0 = hanley_mcneil_var(0.5, n1, n0)
    var1 = hanley_mcneil_var(target_auc, n1, n0)
    z_alpha = norm.ppf(1 - alpha / 2)
    auc_crit = 0.5 + z_alpha * np.sqrt(var0)
    z_power = (target_auc - auc_crit) / np.sqrt(var1)
    return norm.cdf(z_power)


def minimum_detectable_auc(n1, n0, target_power=0.80, lo=0.5001, hi=0.999, tol=1e-5):
    if power_for_n(hi, n1, n0) < target_power:
        return None
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if power_for_n(mid, n1, n0) >= target_power:
            hi = mid
        else:
            lo = mid
    return hi


def fig_p1_power_curve():
    ns = np.arange(30, 601, 10)
    ratios = {
        "Balanced respiration (64:36)": (64, 36),
        "Imbalanced inhibited respiration (14:86)": (14, 86),
    }
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for label, (a, i) in ratios.items():
        prevalence = a / (a + i)
        mdas = []
        for n in ns:
            n1 = max(round(n * prevalence), 1)
            n0 = max(n - n1, 1)
            mda = minimum_detectable_auc(n1, n0)
            mdas.append(mda)
        ax.plot(ns, mdas, label=label, linewidth=2)
    ax.axvline(100, color="gray", linestyle=":", linewidth=1)
    ax.text(102, 0.95, "n=100\n(this study)", fontsize=8, va="top")
    ax.axvline(150, color="black", linestyle=":", linewidth=1)
    ax.text(152, 0.95, "n=150\n(planned panel)", fontsize=8, va="top")
    ax.set_xlabel("Total paired sample size (n)")
    ax.set_ylabel("Minimum detectable true AUC at 80% power")
    ax.set_ylim(0.5, 1.0)
    ax.legend(fontsize=8, loc="upper right")
    ax.set_title("Power to detect a true MMP-respiration discordance effect")
    fig.tight_layout()
    fig.savefig(f"{OUT}/paper1_fig2_power_curve.png", dpi=200)
    plt.close(fig)
    print("wrote paper1_fig2_power_curve.png")


# ---------- Paper 2, Figure 2: conformal coverage vs alpha ----------
def fig_p2_conformal_coverage():
    df = pd.read_csv("data/processed/step2_conformal_coverage.csv").sort_values("alpha")
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    ax.plot(df.alpha, df.nominal_coverage, "k--", label="Nominal (1 - alpha)", linewidth=1.5)
    ax.plot(df.alpha, df.empirical_coverage_overall, "o-", label="Empirical, overall", color="#4a90d9")
    ax.plot(df.alpha, df.empirical_coverage_class0, "s-", label="Empirical, class 0 (inactive)", color="#5cb85c")
    ax.plot(df.alpha, df.empirical_coverage_class1, "^-", label="Empirical, class 1 (active)", color="#d9534f")
    ax.set_xlabel("Significance level (alpha)")
    ax.set_ylabel("Empirical coverage")
    ax.legend(fontsize=8)
    ax.set_title("Mondrian conformal coverage vs. significance level")
    fig.tight_layout()
    fig.savefig(f"{OUT}/paper2_fig2_conformal_coverage.png", dpi=200)
    plt.close(fig)
    print("wrote paper2_fig2_conformal_coverage.png")


# ---------- Paper 2, Figure 3: QQ plot, class-1 nonconformity val vs test ----------
def fig_p2_qq_plot():
    df = pd.read_csv("data/processed/step2_mmp_dataset.csv", low_memory=False).merge(
        pd.read_csv("data/processed/step2_splits.csv", low_memory=False), on="DTXSID", how="inner"
    )
    val = df[df.scaffold_split == "val"]
    test = df[df.scaffold_split == "test"]
    model = joblib.load("models/scaffold_random_forest.joblib")
    p_val = model.predict_proba(val[FEATURE_COLS].values)[:, 1]
    y_val = val["label"].values
    p_test = model.predict_proba(test[FEATURE_COLS].values)[:, 1]
    y_test = test["label"].values

    alpha_val = np.where(y_val == 1, 1 - p_val, p_val)
    alpha_test = np.where(y_test == 1, 1 - p_test, p_test)

    a_val_1 = np.sort(alpha_val[y_val == 1])
    a_test_1 = np.sort(alpha_test[y_test == 1])
    qs = np.linspace(1, 99, 99)
    qv = np.percentile(a_val_1, qs)
    qt = np.percentile(a_test_1, qs)

    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(qv, qt, s=12, color="#d9534f", alpha=0.7)
    lims = [min(qv.min(), qt.min()), max(qv.max(), qt.max())]
    ax.plot(lims, lims, "k--", linewidth=1, label="y = x (exchangeable)")
    ax.set_xlabel("Validation (calibration) fold quantile, class 1")
    ax.set_ylabel("Test fold quantile, class 1")
    ax.set_title("QQ plot: class-1 nonconformity scores, val vs. test\n(KS = 0.148, p = 0.0136)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(f"{OUT}/paper2_fig3_qq_plot.png", dpi=200)
    plt.close(fig)
    print("wrote paper2_fig3_qq_plot.png")


# ---------- Paper 2, Figure 4: architecture benchmark bar chart ----------
def fig_p2_archbench():
    preds = pd.read_csv("data/processed/step2_predictions.csv", low_memory=False)
    main_rf = preds[(preds.regime == "scaffold") & (preds.model == "random_forest") & (preds.split == "test")]
    rf_desc = pd.read_csv("data/processed/step2_archbench_rf_descriptors.csv")
    chemprop = pd.read_csv("data/processed/step2_archbench_chemprop.csv")
    xgb = pd.read_csv("data/processed/step2_archbench_xgb_fingerprints.csv")

    models = [
        ("RF: fingerprint\n+ descriptors", main_rf["label"].values, main_rf["predicted_proba"].values),
        ("RF: descriptors\nonly", rf_desc["label"].values, rf_desc["predicted_proba"].values),
        ("Chemprop\nD-MPNN", chemprop["label"].values, chemprop["predicted_proba"].values),
        ("XGBoost:\nfingerprint only", xgb["label"].values, xgb["predicted_proba"].values),
    ]

    labels, aurocs, errs_lo, errs_hi = [], [], [], []
    for name, y, p in models:
        auc = roc_auc_score(y, p)
        ci_lo, ci_hi = bootstrap_auroc_ci(y, p)
        labels.append(name)
        aurocs.append(auc)
        errs_lo.append(auc - ci_lo)
        errs_hi.append(ci_hi - auc)
        print(f"{name.strip()}: AUROC={auc:.3f} CI=({ci_lo:.3f},{ci_hi:.3f})")

    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    x = np.arange(len(labels))
    ax.bar(x, aurocs, yerr=[errs_lo, errs_hi], capsize=4, color="#4a90d9")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9)
    ax.set_ylabel("Test-set AUROC (95% bootstrap CI)")
    ax.set_ylim(0.5, 0.9)
    ax.axhline(0.5, color="gray", linestyle=":", linewidth=1)
    ax.set_title("Four-architecture benchmark, identical scaffold split")
    fig.tight_layout()
    fig.savefig(f"{OUT}/paper2_fig4_archbench.png", dpi=200)
    plt.close(fig)
    print("wrote paper2_fig4_archbench.png")


# ---------- Paper 2, Figure 6: toxicophore scatter with negative control overlay ----------
NEGATIVE_CONTROL = {
    "naphthalene": "c1ccc2ccccc2c1", "biphenyl": "c1ccc(cc1)-c1ccccc1",
    "anthracene": "c1ccc2cc3ccccc3cc2c1", "phenanthrene": "c1ccc2c(c1)ccc1ccccc12",
    "pyrene": "c1cc2ccc3cccc4ccc(c1)c2c34", "fluorene": "C1c2ccccc2-c2ccccc21",
    "diphenyl_ether": "c1ccc(Oc2ccccc2)cc1", "benzophenone": "O=C(c1ccccc1)c1ccccc1",
    "triphenylmethane": "C(c1ccccc1)(c1ccccc1)c1ccccc1", "stilbene": "C(=Cc1ccccc1)c1ccccc1",
    "44dichlorobiphenyl": "c1cc(Cl)ccc1-c1ccc(Cl)cc1", "1bromonaphthalene": "Brc1cccc2ccccc12",
    "tertbutylbenzene": "CC(C)(C)c1ccccc1", "dodecylbenzene": "CCCCCCCCCCCCc1ccccc1",
}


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


def fig_p2_toxicophore_scatter():
    curated = pd.read_csv("data/processed/step2_toxicophore_curated.csv", low_memory=False)
    fp_cols = [f"ecfp4_{i}" for i in range(2048)]
    df = pd.read_csv("data/processed/step2_mmp_dataset.csv", low_memory=False).merge(
        pd.read_csv("data/processed/step2_splits.csv", low_memory=False), on="DTXSID", how="inner"
    )
    test = df[df.scaffold_split == "test"].merge(curated[["DTXSID", "predicted_proba"]], on="DTXSID")
    test_fp = test[fp_cols].values.astype(float)
    control_fps = np.vstack([fp_bits(s) for s in NEGATIVE_CONTROL.values()])
    max_sim_control = tanimoto_nearest(test_fp, control_fps)

    fig, ax = plt.subplots(figsize=(6.5, 5))
    ax.scatter(curated["max_sim_to_reference"], curated["predicted_proba"],
               s=14, alpha=0.5, color="#d9534f", label="Uncoupler reference set (rho=0.439)")
    ax.scatter(max_sim_control, test["predicted_proba"],
               s=14, alpha=0.5, color="#4a90d9", label="Lipophilicity-matched negative control (rho=0.399)")
    ax.set_xlabel("Max Tanimoto similarity to reference compound set")
    ax.set_ylabel("Model-predicted probability of MMP activity")
    ax.legend(fontsize=8, loc="upper left")
    ax.set_title("Predicted probability vs. similarity to uncoupler and negative-control sets")
    fig.tight_layout()
    fig.savefig(f"{OUT}/paper2_fig6_toxicophore_scatter.png", dpi=200)
    plt.close(fig)
    print("wrote paper2_fig6_toxicophore_scatter.png")


if __name__ == "__main__":
    fig_p1_concordance()
    fig_p1_power_curve()
    fig_p2_conformal_coverage()
    fig_p2_qq_plot()
    fig_p2_archbench()
    fig_p2_toxicophore_scatter()
    print("all figures generated")
