"""Kolliputi follow-up (2026-12-24, evening): regenerate Figure 1 from source
data rather than hand-built summary numbers. Two panels: (a) risk-coverage
curves for all six referral methods at the correct 0.382 classification
threshold, (b) a calibration (reliability) plot, which is threshold-free and
therefore unaffected by the earlier bug.
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CURVES_PATH = "data/processed/step2_uncertainty_baseline_curves_0382.csv"
SCORES_PATH = "data/processed/step2_uncertainty_baseline_scores.csv"
OUT_PATH = "results/figures/figure1_risk_coverage_and_calibration.png"

METHOD_LABELS = {
    "model_disagreement": "Ensemble disagreement",
    "threshold_distance": "Probability margin (Chow's rule)",
    "max_tanimoto_similarity": "Max Tanimoto similarity (AD)",
    "mean_5nn_distance": "Mean 5-NN distance (AD)",
    "conformal_nonconformity": "Conformal nonconformity",
    "random": "Random",
}


def main():
    curves = pd.read_csv(CURVES_PATH)
    scores = pd.read_csv(SCORES_PATH)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    for method, label in METHOD_LABELS.items():
        sub = curves[curves.method == method].sort_values("coverage_pct")
        style = "--" if method in ("max_tanimoto_similarity", "mean_5nn_distance", "random") else "-"
        ax1.plot(sub.coverage_pct, 100 * sub.error_rate, style, marker="o", markersize=4, label=label)
    ax1.set_xlabel("Coverage retained (%)")
    ax1.set_ylabel("Error rate on retained chemicals (%)")
    ax1.set_title("Risk-coverage curves (classification threshold = 0.382)")
    ax1.invert_xaxis()
    ax1.legend(fontsize=7, loc="upper right")
    ax1.grid(alpha=0.3)

    y = scores["label"].values
    p = scores["predicted_proba"].values
    bins = np.linspace(0, 1, 11)
    bin_idx = np.digitize(p, bins) - 1
    bin_idx = np.clip(bin_idx, 0, 9)
    bin_mean_pred, bin_frac_pos, bin_n = [], [], []
    for b in range(10):
        mask = bin_idx == b
        if mask.sum() == 0:
            continue
        bin_mean_pred.append(p[mask].mean())
        bin_frac_pos.append(y[mask].mean())
        bin_n.append(mask.sum())

    ax2.plot([0, 1], [0, 1], "k--", linewidth=1, label="Perfect calibration")
    ax2.plot(bin_mean_pred, bin_frac_pos, "o-", color="#d9534f", label="Locked model")
    for x, yv, n in zip(bin_mean_pred, bin_frac_pos, bin_n):
        ax2.annotate(f"n={n}", (x, yv), fontsize=6, textcoords="offset points", xytext=(5, 5))
    ax2.set_xlabel("Mean predicted probability (bin)")
    ax2.set_ylabel("Observed fraction active (bin)")
    ax2.set_title("Calibration (reliability) plot, scaffold-test set")
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 1)
    ax2.legend(fontsize=8, loc="upper left")
    ax2.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(OUT_PATH, dpi=200)
    print(f"wrote {OUT_PATH}")

    ece = 0.0
    n_total = len(p)
    for x, yv, n in zip(bin_mean_pred, bin_frac_pos, bin_n):
        ece += (n / n_total) * abs(x - yv)
    print(f"Expected Calibration Error (10 equal-width bins): {ece:.4f}")


if __name__ == "__main__":
    main()
