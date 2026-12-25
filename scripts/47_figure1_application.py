"""Kolliputi follow-up (2026-12-24, late night): regenerate the application's
actual Figure 1 (embedded in MitoTox_AI_Application_Combined.docx as image1.png)
from source data. Panels (a) scaffold separation and (b) referral decision are
unchanged (already correct, threshold-free / already at 0.382). Panel (c) is
rebuilt as full risk-coverage curves at the correct 0.382 classification
threshold, replacing the stale single-threshold-0.50 bar chart. Panel (d) is
new: the calibration/reliability plot, added per Kolliputi's "Figure 1 with
risk-coverage curves and a calibration plot" request.
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CURVES_PATH = "data/processed/step2_uncertainty_baseline_curves_0382.csv"
SCORES_PATH = "data/processed/step2_uncertainty_baseline_scores.csv"
OUT_PATH = "results/figures/figure1_application.png"

COLORS = {
    "threshold_distance": "#2e5f8a",
    "model_disagreement": "#c9a26a",
    "conformal_nonconformity": "#4e8a5e",
    "random": "#888888",
    "mean_5nn_distance": "#9b7fb5",
    "max_tanimoto_similarity": "#8a6a52",
}
LABELS = {
    "threshold_distance": "Calibrated prob.",
    "model_disagreement": "Vote disagreement",
    "conformal_nonconformity": "Conformal",
    "random": "Random referral",
    "mean_5nn_distance": "Mean sim. 5-NN",
    "max_tanimoto_similarity": "Max Tanimoto",
}
ORDER = ["threshold_distance", "model_disagreement", "conformal_nonconformity",
         "random", "mean_5nn_distance", "max_tanimoto_similarity"]


def main():
    curves = pd.read_csv(CURVES_PATH)
    scores = pd.read_csv(SCORES_PATH)

    fig, axes = plt.subplots(1, 4, figsize=(20, 4.3))
    ax_a, ax_b, ax_c, ax_d = axes

    # panel a: scaffold separation (unchanged, locked, threshold-free)
    ax_a.plot([0, 0], [0.5, 0.892], color="#5b84a8", linewidth=3)
    ax_a.plot(0, 0.892, "o", color="#5b84a8", markersize=10)
    ax_a.text(0, 0.905, "0.892", ha="center", color="#5b84a8", fontsize=13)
    ax_a.plot([1, 1], [0.5, 0.796], color="#1f3f66", linewidth=3)
    ax_a.plot(1, 0.796, "o", color="#1f3f66", markersize=10)
    ax_a.text(1, 0.809, "0.796", ha="center", color="#1f3f66", fontsize=13)
    ax_a.axhline(0.867, color="gray", linestyle="--", linewidth=1.2)
    ax_a.text(0.45, 0.875, "ceiling 0.867", color="gray", fontsize=10, ha="center")
    ax_a.set_xlim(-0.6, 1.6)
    ax_a.set_ylim(0.5, 0.95)
    ax_a.set_xticks([0, 1])
    ax_a.set_xticklabels(["Random\nsplit", "Scaffold\nheld out"])
    ax_a.set_ylabel("AUROC (0.5 = chance)")
    ax_a.set_title("Scaffold separation")

    # panel b: referral decision at the shipped 0.382 threshold (unchanged)
    op = pd.read_csv("data/processed/step2_operating_point_table_0382.csv")
    all_err = curves[curves.method == "threshold_distance"].query("coverage_pct == 100").error_rate.iloc[0]
    predict_err = op[(op.method == "threshold_distance") & (op.coverage_pct == 80)].error_rate.iloc[0]
    refer_n = 1091 - 873
    refer_err_count = all_err * 1091 - predict_err * 873
    refer_err = refer_err_count / refer_n
    bars = ax_b.bar(["All", "Predict", "Refer"],
                     [100 * all_err, 100 * predict_err, 100 * refer_err],
                     color=["#6f93ab", "#1f3f66", "#c7701f"])
    for rect, val in zip(bars, [all_err, predict_err, refer_err]):
        ax_b.text(rect.get_x() + rect.get_width() / 2, 100 * val + 1.5,
                   f"{100*val:.1f}%", ha="center", fontsize=13,
                   color=rect.get_facecolor())
    ax_b.set_ylabel("Prediction error rate (%)")
    ax_b.set_title("Referral decision")
    ax_b.set_ylim(0, 65)

    # panel c: full risk-coverage curves at 0.382 (replaces stale bar chart)
    for method in ORDER:
        sub = curves[curves.method == method].sort_values("coverage_pct")
        style = "--" if method in ("max_tanimoto_similarity", "mean_5nn_distance", "random") else "-"
        ax_c.plot(sub.coverage_pct, 100 * sub.error_rate, style, marker="o",
                  markersize=4, color=COLORS[method], label=LABELS[method])
    ax_c.set_xlabel("Coverage retained (%)")
    ax_c.set_ylabel("Error rate on retained chemicals (%)")
    ax_c.set_title("Reliability signals\n(classification threshold 0.382)")
    ax_c.invert_xaxis()
    ax_c.legend(fontsize=6.5, loc="upper right")
    ax_c.grid(alpha=0.3)

    # panel d: calibration / reliability plot (new)
    y = scores["label"].values
    p = scores["predicted_proba"].values
    bins = np.linspace(0, 1, 11)
    bin_idx = np.clip(np.digitize(p, bins) - 1, 0, 9)
    bin_mean_pred, bin_frac_pos, bin_n = [], [], []
    for b in range(10):
        mask = bin_idx == b
        if mask.sum() == 0:
            continue
        bin_mean_pred.append(p[mask].mean())
        bin_frac_pos.append(y[mask].mean())
        bin_n.append(mask.sum())
    ax_d.plot([0, 1], [0, 1], "k--", linewidth=1, label="Perfect calibration")
    ax_d.plot(bin_mean_pred, bin_frac_pos, "o-", color="#c7701f", label="Locked model")
    ax_d.set_xlabel("Mean predicted probability (bin)")
    ax_d.set_ylabel("Observed fraction active (bin)")
    ax_d.set_title("Calibration")
    ax_d.set_xlim(0, 1)
    ax_d.set_ylim(0, 1)
    ax_d.legend(fontsize=8, loc="upper left")
    ax_d.grid(alpha=0.3)

    ece = sum((n / len(p)) * abs(x - yv) for x, yv, n in zip(bin_mean_pred, bin_frac_pos, bin_n))
    ax_d.text(0.05, 0.9, f"ECE = {ece:.3f}", fontsize=9)

    for ax, letter in zip(axes, "abcd"):
        ax.text(-0.18, 1.08, letter, transform=ax.transAxes, fontsize=18,
                fontweight="bold", va="top")

    fig.tight_layout()
    fig.savefig(OUT_PATH, dpi=200)
    print(f"wrote {OUT_PATH}")
    print(f"panel b: All={100*all_err:.1f}%  Predict={100*predict_err:.1f}%  Refer={100*refer_err:.1f}%")
    print(f"panel d ECE: {ece:.4f}")


if __name__ == "__main__":
    main()
