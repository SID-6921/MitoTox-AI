"""Kolliputi, three-reviews round (2026-12-25).

Item ONE (blocks three other things): retained confusion matrices for
All / Predict (retained) / Refer / retained-negative-calls, with
sensitivity, specificity, PPV, NPV, FNR, FOR and bootstrap 95% CIs.

Then: set Criterion B's bar from the retained confusion matrix (not the
population rate), compute its power at the Aim 2 panel design (~70
Refer / ~130 Predict), compute joint power with Criterion A, and report
whether n=200 suffices.

Referral/retained definition matches the locked product: margin
referral |p - 0.5|, 20% referred (Refer), 80% retained (Predict), at
the shipped classification threshold 0.382.
"""
import numpy as np
import pandas as pd

SEED = 0
N_BOOT = 10000
N_SIM = 50000
THRESHOLD = 0.382
REFERRAL_FRAC = 0.20
SCORES_PATH = "data/processed/step2_uncertainty_baseline_scores.csv"


def confusion(y, p, thresh=THRESHOLD):
    yhat = (p >= thresh).astype(int)
    tp = int(np.sum((y == 1) & (yhat == 1)))
    fp = int(np.sum((y == 0) & (yhat == 1)))
    tn = int(np.sum((y == 0) & (yhat == 0)))
    fn = int(np.sum((y == 1) & (yhat == 0)))
    return tp, fp, tn, fn


def rates(tp, fp, tn, fn):
    sens = tp / (tp + fn) if (tp + fn) else np.nan
    spec = tn / (tn + fp) if (tn + fp) else np.nan
    ppv = tp / (tp + fp) if (tp + fp) else np.nan
    npv = tn / (tn + fn) if (tn + fn) else np.nan
    fnr = fn / (fn + tp) if (fn + tp) else np.nan
    FOR = fn / (fn + tn) if (fn + tn) else np.nan
    return dict(sens=sens, spec=spec, ppv=ppv, npv=npv, fnr=fnr, FOR=FOR,
                n=tp + fp + tn + fn, tp=tp, fp=fp, tn=tn, fn=fn)


def bootstrap_ci(y, p, metric_keys, n_boot=N_BOOT, seed=SEED, thresh=THRESHOLD):
    rng = np.random.default_rng(seed)
    n = len(y)
    samples = {k: [] for k in metric_keys}
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        yb, pb = y[idx], p[idx]
        r = rates(*confusion(yb, pb, thresh))
        for k in metric_keys:
            if not np.isnan(r[k]):
                samples[k].append(r[k])
    out = {}
    for k in metric_keys:
        arr = np.array(samples[k])
        if len(arr) == 0:
            out[k] = (np.nan, np.nan, np.nan, 0)
        else:
            out[k] = (np.mean(arr), np.percentile(arr, 2.5), np.percentile(arr, 97.5), len(arr))
    return out


def print_group(name, y, p, metric_keys):
    r = rates(*confusion(y, p))
    print(f"\n--- {name} (n={r['n']}, TP={r['tp']} FP={r['fp']} TN={r['tn']} FN={r['fn']}) ---")
    if r["tn"] == 0 and r["fn"] == 0:
        print("  every chemical in this subgroup is classified POSITIVE at threshold 0.382")
        print("  (zero negative calls here) -> specificity, NPV, FNR, FOR are undefined (0/0), not computed")
    ci = bootstrap_ci(y, p, metric_keys)
    for k in metric_keys:
        mean, lo, hi, nb = ci[k]
        if np.isnan(mean):
            print(f"  {k}: undefined for this subgroup")
            continue
        print(f"  {k}: point={r[k]:.4f}  bootstrap mean={mean:.4f}  95% CI [{lo:.4f}, {hi:.4f}]  (n_boot_valid={nb})")
    return r


def main():
    scores = pd.read_csv(SCORES_PATH)
    y = scores["label"].values
    p = scores["predicted_proba"].values
    n_total = len(y)
    assert n_total == 1091, f"expected n=1091, got {n_total}"

    margin = -np.abs(p - 0.5)
    order = np.argsort(margin)  # most uncertain (closest to 0.5) first... wait, margin=-|p-0.5|, ascending margin = most negative = largest |p-0.5| = most CONFIDENT first
    # we want most UNCERTAIN (smallest |p-0.5|) referred -> largest margin (closest to 0, since margin is negative)
    order = np.argsort(-margin)  # descending margin = ascending |p-0.5| = most uncertain first
    n_refer = int(round(n_total * REFERRAL_FRAC))
    refer_idx = order[:n_refer]
    predict_idx = order[n_refer:]

    # sanity check against already-published operating point numbers
    y_pred_check = (p[predict_idx] >= THRESHOLD).astype(int)
    err_predict_check = np.mean(y_pred_check != y[predict_idx])
    assert abs(err_predict_check - 0.1730) < 0.002, f"Predict error mismatch: {err_predict_check}"
    print(f"sanity check: Predict error rate = {err_predict_check:.4f} (matches published 17.3%)")

    all_keys = ["sens", "spec", "ppv", "npv", "fnr", "FOR"]
    r_all = print_group("ALL (n=1091)", y, p, all_keys)
    r_predict = print_group("PREDICT / retained (n=873, 80% coverage)", y[predict_idx], p[predict_idx], all_keys)
    r_refer = print_group("REFER (n=218, 20% referred)", y[refer_idx], p[refer_idx], all_keys)

    # retained negative calls: within Predict, those called negative (p < threshold)
    neg_call_mask = p[predict_idx] < THRESHOLD
    y_negcall = y[predict_idx][neg_call_mask]
    p_negcall = p[predict_idx][neg_call_mask]
    n_negcall = len(y_negcall)
    fn_negcall = int(np.sum(y_negcall == 1))
    tn_negcall = int(np.sum(y_negcall == 0))
    assert fn_negcall + tn_negcall == n_negcall
    for_point = fn_negcall / n_negcall
    print(f"\n--- RETAINED NEGATIVE CALLS (n={n_negcall}, within Predict, p<{THRESHOLD}) ---")
    print(f"  TN={tn_negcall} FN={fn_negcall}")
    print(f"  FOR (point) = {for_point:.4f}  (this replaces the earlier population-derived 0.094)")

    rng = np.random.default_rng(SEED)
    for_boot = []
    for _ in range(N_BOOT):
        idx = rng.integers(0, n_negcall, n_negcall)
        yb = y_negcall[idx]
        for_boot.append(yb.mean())
    for_boot = np.array(for_boot)
    for_lo, for_hi = np.percentile(for_boot, 2.5), np.percentile(for_boot, 97.5)
    print(f"  FOR bootstrap: mean={for_boot.mean():.4f}, 95% CI [{for_lo:.4f}, {for_hi:.4f}]")
    print(f"  NPV = 1 - FOR = {1-for_point:.4f}")

    # ================= Criterion B: set bar from retained confusion matrix =================
    print("\n" + "=" * 70)
    print("CRITERION B: bar set from retained (Predict) confusion matrix")
    print("=" * 70)

    ATTENUATION_TOLERANCE = 0.30  # same tolerance already adopted for Criterion A; not re-derived here, applied consistently
    allowable_max_for = for_point * (1 + ATTENUATION_TOLERANCE)
    print(f"Retrospective retained FOR (point estimate): {for_point:.4f}")
    print(f"Allowable max prospective FOR, at {int(ATTENUATION_TOLERANCE*100)}% attenuation "
          f"(same tolerance as Criterion A, applied here for consistency, not re-derived): {allowable_max_for:.4f}")
    print("This is the bar: Criterion B passes if the one-sided 95% upper CI on prospective")
    print("retained FOR is at or below this value.")

    # frac of Predict chemicals that are negative calls, used to size the prospective subsample
    frac_negcall_in_predict = n_negcall / len(predict_idx)
    print(f"\nFraction of Predict (retained) chemicals that are negative calls: {frac_negcall_in_predict:.4f}")

    n_refer_panel = 70
    n_predict_panel = 130
    n_negcall_panel = int(round(n_predict_panel * frac_negcall_in_predict))
    print(f"At the Aim 2 panel design ({n_refer_panel} Refer / {n_predict_panel} Predict), "
          f"expected negative-call count: {n_negcall_panel}")

    # ============ joint power simulation: bootstrap-resample whole panels from real data ============
    print("\n" + "=" * 70)
    print("JOINT POWER SIMULATION (Criterion A and Criterion B together)")
    print("=" * 70)
    print(f"N_SIM={N_SIM} panels. Each panel: resample {n_refer_panel} rows from the real Refer")
    print(f"population + {n_predict_panel} rows from the real Predict population (with replacement),")
    print("matching the panel's two-stratum design using the model's own retrospective behavior")
    print("as the data-generating process (same assumption Criterion A's existing design already makes).")

    y_refer_pool, p_refer_pool = y[refer_idx], p[refer_idx]
    y_predict_pool, p_predict_pool = y[predict_idx], p[predict_idx]

    rng = np.random.default_rng(SEED + 1)
    z_95 = 1.6448536269514722  # one-sided 95% bound (Kolliputi specified one-sided throughout), not the two-sided 1.96

    pass_a_count = 0
    pass_b_count = 0
    pass_both_count = 0

    for _ in range(N_SIM):
        ridx = rng.integers(0, len(y_refer_pool), n_refer_panel)
        pidx = rng.integers(0, len(y_predict_pool), n_predict_panel)
        y_r, p_r = y_refer_pool[ridx], p_refer_pool[ridx]
        y_p, p_p = y_predict_pool[pidx], p_predict_pool[pidx]

        yhat_r = (p_r >= THRESHOLD).astype(int)
        yhat_p = (p_p >= THRESHOLD).astype(int)
        err_r = np.mean(yhat_r != y_r)
        err_p = np.mean(yhat_p != y_p)
        gap = err_r - err_p
        se_gap = np.sqrt(err_r * (1 - err_r) / n_refer_panel + err_p * (1 - err_p) / n_predict_panel)
        lcb_gap = gap - z_95 * se_gap
        pass_a = lcb_gap > 0.10

        neg_mask = p_p < THRESHOLD
        n_neg = neg_mask.sum()
        if n_neg > 0:
            for_p = y_p[neg_mask].mean()
            se_for = np.sqrt(for_p * (1 - for_p) / n_neg) if 0 < for_p < 1 else 0.0
            ucb_for = for_p + z_95 * se_for
        else:
            ucb_for = 0.0
        pass_b = ucb_for <= allowable_max_for

        pass_a_count += pass_a
        pass_b_count += pass_b
        pass_both_count += (pass_a and pass_b)

    power_a = pass_a_count / N_SIM
    power_b = pass_b_count / N_SIM
    power_joint = pass_both_count / N_SIM

    print(f"\nPower, Criterion A alone (resampled from real retrospective data, replicating it exactly): {power_a:.4f}")
    print(f"Power, Criterion B alone (same resampling, bar = {allowable_max_for:.4f}): {power_b:.4f}")
    print(f"JOINT power (both must pass): {power_joint:.4f}")
    print(f"\nn=200 (70 Refer / 130 Predict) {'SUFFICES' if power_joint >= 0.80 else 'DOES NOT SUFFICE'} "
          f"at the conventional 80% joint-power bar.")


if __name__ == "__main__":
    main()
