"""Block D (Kolliputi): Aim 2 power simulation.

Two sample-size questions, both using the locked model's existing
1,091-chemical scaffold-test set as the preliminary-data source (per the
Aims page: "80% power by simulation on preliminary data").

1. n for the lower 95% CI bound on prospective AUROC to clear 0.70.
   SE of bootstrap AUROC scales as 1/sqrt(n) for a fixed underlying
   population (DeLong/bootstrap variance of AUROC depends on n through the
   usual sqrt(n) rate). Estimate SE at n=1091 directly by bootstrap, then
   solve point_estimate - 1.96*SE(n) = 0.70 for n via the scaling relation
   SE(n) = SE(1091) * sqrt(1091/n), assuming the prospective sample has the
   same AUROC and prevalence as the current locked test set (conservative:
   actual prospective performance may differ).

2. n for 80% power, one-sided alpha=0.05, to detect a 10-point absolute
   error-rate difference between Refer and Predict chemicals, using the
   ACTUAL observed Predict/Refer error rates at the 80%-coverage operating
   point (margin referral, the adopted primary method) as the baseline
   proportions for the power calculation - not an assumed round number.
"""
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from statsmodels.stats.power import NormalIndPower
from statsmodels.stats.proportion import proportion_effectsize

SEED = 42
RNG = np.random.default_rng(SEED)
N_BOOT = 2000
THRESHOLD = 0.5

DATASET_PATH = "data/processed/step2_mmp_dataset.csv"
SPLITS_PATH = "data/processed/step2_splits.csv"
PREDICTIONS_PATH = "data/processed/step2_predictions.csv"


def main():
    df = pd.read_csv(DATASET_PATH, low_memory=False).merge(
        pd.read_csv(SPLITS_PATH, low_memory=False), on="DTXSID", how="inner"
    )
    preds = pd.read_csv(PREDICTIONS_PATH, low_memory=False)
    test = df[df.scaffold_split == "test"].merge(
        preds[(preds.regime == "scaffold") & (preds.model == "random_forest") & (preds.split == "test")]
        [["DTXSID", "predicted_proba"]], on="DTXSID"
    )
    y = test["label"].values
    p = test["predicted_proba"].values
    n0 = len(y)

    point_auroc = roc_auc_score(y, p)
    boot_aurocs = []
    for _ in range(N_BOOT):
        idx = RNG.integers(0, n0, size=n0)
        yb = y[idx]
        if len(set(yb)) < 2:
            continue
        boot_aurocs.append(roc_auc_score(yb, p[idx]))
    se_n0 = np.std(boot_aurocs)
    print(f"locked test set: n={n0}, AUROC={point_auroc:.4f}, bootstrap SE at n={n0}: {se_n0:.4f}")
    print(f"95% CI at n={n0}: ({point_auroc - 1.96*se_n0:.4f}, {point_auroc + 1.96*se_n0:.4f})")

    target_lower_bound = 0.70
    margin_needed = point_auroc - target_lower_bound
    if margin_needed <= 0:
        print("point estimate itself is below the target lower bound; no n solves this under this model.")
    else:
        se_needed = margin_needed / 1.96
        n_required = int(np.ceil(n0 * (se_n0 / se_needed) ** 2))
        print(f"\nAUROC lower-bound requirement: point_estimate({point_auroc:.4f}) - 1.96*SE(n) >= {target_lower_bound}")
        print(f"SE needed <= {se_needed:.4f} (currently {se_n0:.4f} at n={n0})")
        print(f"n required (assuming same AUROC/prevalence as the locked test set): {n_required}")

        # empirical check: directly bootstrap-resample at the computed n_required
        # from the existing population (with replacement) to confirm the scaling
        # law holds in practice, not just in theory
        boot_aurocs_at_n = []
        for _ in range(N_BOOT):
            idx = RNG.integers(0, n0, size=n_required)
            yb = y[idx]
            if len(set(yb)) < 2:
                continue
            boot_aurocs_at_n.append(roc_auc_score(yb, p[idx]))
        se_check = np.std(boot_aurocs_at_n)
        mean_at_n = np.mean(boot_aurocs_at_n)
        print(f"empirical check at n={n_required}: mean AUROC={mean_at_n:.4f}, SE={se_check:.4f}, "
              f"implied lower bound={mean_at_n - 1.96*se_check:.4f}")

    # part 2: power for a 10-point absolute error-rate difference, Refer vs Predict
    print("\n=== Part 2: Refer vs Predict error-rate difference, 80% power, one-sided alpha=0.05 ===")
    margin_unc = -np.abs(p - 0.5)
    n_refer = int(round(n0 * 0.20))
    order = np.argsort(-margin_unc)
    refer_idx = order[:n_refer]
    predict_idx = order[n_refer:]

    y_pred_refer = (p[refer_idx] >= THRESHOLD).astype(int)
    y_pred_predict = (p[predict_idx] >= THRESHOLD).astype(int)
    err_refer = (y_pred_refer != y[refer_idx]).mean()
    err_predict = (y_pred_predict != y[predict_idx]).mean()
    print(f"observed Refer error rate (n={len(refer_idx)}): {err_refer:.4f}")
    print(f"observed Predict error rate (n={len(predict_idx)}): {err_predict:.4f}")
    print(f"observed absolute difference: {err_refer - err_predict:.4f}")

    target_diff = 0.10
    baseline_predict_err = err_predict
    target_refer_err = baseline_predict_err + target_diff
    effect_size = proportion_effectsize(target_refer_err, baseline_predict_err)
    print(f"\ntarget effect: Predict error={baseline_predict_err:.4f}, "
          f"Refer error={target_refer_err:.4f} (+{target_diff} absolute), "
          f"Cohen's h={effect_size:.4f}")

    analysis = NormalIndPower()
    n_per_group = analysis.solve_power(effect_size=abs(effect_size), alpha=0.05, power=0.80,
                                        ratio=1.0, alternative="larger")
    print(f"n required per group (equal allocation, one-sided alpha=0.05, 80% power): {np.ceil(n_per_group):.0f}")

    # also report at the 20%/80% allocation ratio actually used by the product
    # (Refer group smaller than Predict group, ratio = n_predict/n_refer = 4)
    n_refer_group = analysis.solve_power(effect_size=abs(effect_size), alpha=0.05, power=0.80,
                                          ratio=4.0, alternative="larger")
    print(f"n required for the Refer group specifically, at the product's actual 20/80 allocation "
          f"(ratio=4): {np.ceil(n_refer_group):.0f} (implies Predict group = "
          f"{np.ceil(n_refer_group)*4:.0f}, total = {np.ceil(n_refer_group)*5:.0f})")


if __name__ == "__main__":
    main()
