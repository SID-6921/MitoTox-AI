"""Extends script 48: wider n-search for Criterion B's 80% power point,
whether the asymmetric referral rule's lower FOR rescues feasibility at
n=200, and a sensitivity table across attenuation-tolerance choices.
Uses the correctly-specified one-sided 95% bounds throughout (z=1.645
for Criterion A's Wald LCB, Wilson alpha=0.10 upper endpoint for
Criterion B's UCB, matching a one-sided 95% bound exactly).
"""
import numpy as np
import pandas as pd
from statsmodels.stats.proportion import proportion_confint

SEED = 1
RNG = np.random.default_rng(SEED)
N_SIM = 20000
THRESHOLD = 0.382
SCORES_PATH = "data/processed/step2_uncertainty_baseline_scores.csv"


def main():
    scores = pd.read_csv(SCORES_PATH)
    y_all = scores.label.values
    p_all = scores.predicted_proba.values
    margin = scores.threshold_distance.values
    n = len(scores)
    n_refer = int(round(n * 0.20))
    order = np.argsort(-margin)
    refer_mask = np.zeros(n, dtype=bool)
    refer_mask[order[:n_refer]] = True
    predict_mask = ~refer_mask

    neg_call_mask = predict_mask & (p_all < THRESHOLD)
    retro_for = (y_all[neg_call_mask] == 1).mean()
    retro_n_negcall = neg_call_mask.sum()
    frac_negcall_in_predict = retro_n_negcall / predict_mask.sum()
    retro_err_refer = (((p_all[refer_mask] >= THRESHOLD).astype(int)) != y_all[refer_mask]).mean()
    retro_err_predict = (((p_all[predict_mask] >= THRESHOLD).astype(int)) != y_all[predict_mask]).mean()
    bar = retro_for * 1.30
    bar_a = 0.10

    def joint_power(n_refer_panel, n_predict_panel, for_point, bar_for, n_sim=N_SIM):
        a_pass = b_pass = joint_pass = 0
        for _ in range(n_sim):
            err_r = RNG.binomial(n_refer_panel, retro_err_refer) / n_refer_panel
            err_p = RNG.binomial(n_predict_panel, retro_err_predict) / n_predict_panel
            diff = err_r - err_p
            se = np.sqrt(err_r * (1 - err_r) / n_refer_panel + err_p * (1 - err_p) / n_predict_panel)
            pa = (diff - 1.6448536269514722 * se > bar_a) if se > 0 else (diff > bar_a)
            n_neg = RNG.binomial(n_predict_panel, frac_negcall_in_predict)
            if n_neg == 0:
                pb = True
            else:
                k_fn = RNG.binomial(n_neg, for_point)
                _, ub = proportion_confint(k_fn, n_neg, alpha=0.10, method="wilson")
                pb = ub <= bar_for
            a_pass += pa
            b_pass += pb
            joint_pass += (pa and pb)
        return a_pass / n_sim, b_pass / n_sim, joint_pass / n_sim

    print("=" * 70)
    print("EXTENDED n-SEARCH for 80% joint power (symmetric rule)")
    print("=" * 70)
    print(f"Retrospective retained FOR: {retro_for:.4f}, bar (+30%): {bar:.4f}")
    found = False
    for mult in list(np.arange(1.0, 5.01, 0.5)) + list(range(6, 16, 2)):
        nr = int(round(70 * mult))
        npred = int(round(130 * mult))
        pa_, pb_, pj_ = joint_power(nr, npred, retro_for, bar)
        flag = ""
        if pj_ >= 0.80 and not found:
            flag = "  <-- first to clear 80% joint power"
            found = True
        print(f"  n={nr+npred:5d} (Refer={nr:4d}, Predict={npred:4d}): "
              f"A={pa_:.1%} B={pb_:.1%} joint={pj_:.1%}{flag}")
    if not found:
        print("  80% joint power not reached even at ~15x the original panel size.")

    print("\n" + "=" * 70)
    print("Does the asymmetric rule's lower retained FOR rescue Criterion B at n=200?")
    print("=" * 70)
    t_star = THRESHOLD
    cost_ratio = (1 - t_star) / t_star
    cost_scores = np.where(p_all < t_star, p_all * cost_ratio, (1 - p_all) * 1.0)
    order_cost = np.argsort(-cost_scores)
    k80 = int(round(n * 0.80))
    refer_now = order_cost[: n - k80]
    retained_idx = np.setdiff1d(np.arange(n), refer_now)
    y_r, p_r = y_all[retained_idx], p_all[retained_idx]
    neg_mask_r = p_r < t_star
    asym_for_80 = (y_r[neg_mask_r] == 1).mean()
    asym_frac_negcall = neg_mask_r.sum() / len(retained_idx)
    print(f"Asymmetric rule at 80% coverage: retained FOR = {asym_for_80:.4f} "
          f"(vs symmetric {retro_for:.4f}), negative-call fraction = {asym_frac_negcall:.4f} "
          f"(vs symmetric {frac_negcall_in_predict:.4f})")
    bar_asym = asym_for_80 * 1.30
    pa_, pb_, pj_ = joint_power(70, 130, asym_for_80, bar_asym)
    print(f"Joint power at n=200 USING the asymmetric rule's own retained FOR and bar: "
          f"A={pa_:.1%} B={pb_:.1%} joint={pj_:.1%}")

    print("\n" + "=" * 70)
    print("SENSITIVITY: Criterion B power at n=200 under different tolerance choices")
    print("=" * 70)
    for tol in (0.30, 0.50, 0.75, 1.00, 1.50):
        bar_tol = retro_for * (1 + tol)
        _, pb_, _ = joint_power(70, 130, retro_for, bar_tol)
        print(f"  tolerance +{tol:.0%}: bar={bar_tol:.4f}, Criterion B power at n=200: {pb_:.1%}")


if __name__ == "__main__":
    main()
