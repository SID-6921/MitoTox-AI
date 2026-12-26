# MitoTox AI Phase I — Locked Specification

Lock version: `phase1-v1.1`
Lock date: 2026-12-24
Repo: `SID-6921/MitoTox-AI`

This document freezes the Phase I preliminary-data engine. From this lock point forward, the artifacts below do not change without a new lock version and a written reason here. This is the reference point against which any prospective or external validation is measured.

## Version history

- **`phase1-v1` (2026-12-24, same day, superseded): incomplete.** Froze the model, split, and most thresholds, but omitted the shipped high-sensitivity classification threshold (0.382, locked separately back in Step 3, 2026-10-29/30) from `thresholds_locked.json`. As a direct consequence, `predict_cli.py` and the report schema shipped using 0.5 as the classification threshold, a value the model card never actually used for any of its own headline numbers. Caught during a post-lock review when Kolliputi asked for a CCR comparison at "the shipped operating point rather than the 0.5 default," which surfaced that 0.382 was never in the lock artifact at all.
- **`phase1-v1.1` (2026-12-24, current)**: adds the 0.382 threshold to `thresholds_locked.json`, fixes `predict_cli.py` and the schema to use it, and recomputes every threshold-dependent number that had been silently computed at 0.5 (see Corrections below). v1 is superseded, not amended in place, so the record shows what was wrong and when it was fixed rather than quietly presenting a single clean history.

## What is locked

| Artifact | Path | SHA-256 |
|---|---|---|
| MMP classifier | `models/scaffold_random_forest.joblib` | `a03d0b6ee472493d1cbfa7dc65ba99304b98f2dbda974550a0831ab8b9070c0c` |
| Cytotoxicity classifier (provisional control) | `models/scaffold_cytotox_random_forest.joblib` | `53bf406225b54143b7f9eded3a69033fa50ab22f894405a06dfebd96e327de12` |
| Conformal calibration pools | `models/conformal_calibration_pools.npz` | computed from val fold, see `thresholds_locked.json` |
| Analysis thresholds | `thresholds_locked.json` | see `thresholds_locked.sha256` |
| Inference environment | `requirements_inference.txt` | pinned, scikit-learn==1.9.0 matching the pickled model exactly |
| Full analysis environment | `requirements_locked.txt` | pinned |
| Report schema | `schemas/mitotox_report_schema.json` | JSON Schema draft-07 |

Verify the thresholds file has not drifted: `sha256sum -c thresholds_locked.sha256`.

## Scope (Phase I)

Single phenotype: TOX21_MMP_ratio (mitochondrial membrane potential disruption) only. Not a composite mitochondrial-toxicity score. See `MODEL_CARD.md` for full evaluation results, uncertainty methodology, and known limitations.

## Closed items (will not be revisited without new data)

- **Leakage**: nearest-train-neighbor similarity audit found no leakage (excluding near-duplicate test chemicals does not hurt performance). Closed.
- **Hitcall = -1 sensitivity**: zero affected rows in the MMP population; 4 affected rows in the cytotoxicity population, immaterial to results. Closed.
- **Hybrid referral rule** (margin OR conformal-ambiguous): tested, found worse than margin-alone at matched coverage. Dropped; margin-alone remains the primary referral signal.

## Open items carried forward (not resolved at this lock, explicitly out of scope for Phase I)

- **Matched cytotoxicity control rerun**: the ideal specificity check against `TOX21_MMP_viability` (aeid 799, the assay's true paired viability control) is blocked on an EPA invitrodb v4.3 host outage (`clowder.edap-cluster.com`). To be completed when that access returns; not required to close Phase I.
- **Acyclic validation**: no held-out acyclic test data exists in the current invitrodb release. Internal k-fold estimate only (AUROC 0.850). Aim 1 commits to acyclic validation via a later invitrodb release when one adds acyclic MMP screening data.
- **True in silico prospective validation (Block E, closed negative)**: the original design compared the current (v4.3-derived) MMP chemical population against an earlier invitrodb release (v3.3, July 2020) to find chemicals "new" to testing since the model was built, intending to score those as a blinded prospective set. This does not work: v3.3's raw aeid=1854 pull (10,495 rows) and v4.3's (10,500 rows) are nearly identical in size, meaning EPA has not re-screened new chemicals on this assay between the two releases. v4.3 reprocesses the same 2020 screening batch rather than adding new chemical-assay pairs. There is no genuine "chemicals tested after the model was locked" population to use as a prospective test set from invitrodb alone. **Conclusion: in silico prospective validation via release-version comparison is not achievable with current EPA data for this endpoint.** Prospective validation, if pursued, needs either (a) a wet-lab-generated panel of chemicals not in invitrodb at all, or (b) a different EPA data source entirely. Recorded here as a genuine scope limitation, not a bug to fix.
- **Tox21 temporal/batch metadata for a within-data prospective split**: checked whether the hitcall data carries a true screening date or batch field that would support a temporal split. It does not, as far as the currently-downloaded data shows. `spid` is a sample/plate library identifier (e.g. `Tox21_110001`), not a date. `m4id`/`m5id` are monotonically increasing database row IDs that may track data-processing order but are not verified to track actual screening date. Richer per-sample metadata that might resolve this lives on the invitrodb v4.3 Clowder host, which has been down for this entire project (same outage noted above). Open, not closed, pending that host returning.

## Corrections since lock (2026-12-24, post-lock review)

Documentation-only corrections, no change to the locked model artifact or thresholds:

- `MODEL_CARD.md` previously stated the locked AUROC (0.796) reaches "~92% of" the assay self-consistency ceiling (0.8667). Wrong denominator; AUROC floors at 0.5, so the correct share of attainable discrimination above chance is (0.796-0.5)/(0.8667-0.5) = 80.7%. Removed the percentage entirely and stated headroom (~0.07 AUROC points) instead, per the same correction applied to the grant's aims page.
- Softened "ceiling below which model error cannot be meaningfully reduced" (both the label-noise and the assay-ceiling statements) to "indicates a practical ceiling near this value," since replicate concordance estimates assay reproducibility, not a proven upper bound.
- The acyclic internal-CV active count was reported as 54 in an earlier communication; the correct count, confirmed directly from `data/processed/step2_acyclic_internal_cv.csv`, is 67 (prevalence 4.12%). `MODEL_CARD.md` and the paper draft now lead with precision-recall lift over no-skill (10.5-fold acyclic vs. 2.1-fold deployed) rather than raw AUROC (0.850 vs. 0.796), since the two subpopulations have very different prevalence and raw AUROC is not a valid comparison here. Also now states explicitly that the locked engine's own acyclic performance is unknowable in principle (every acyclic chemical is in its training set); the k-fold estimate is of the pipeline, not the locked artifact.
- Lock reproducibility verified directly: the locked model against the locked test set reproduces AUROC 0.795523 and AUPRC 0.450932 (both round to the reported 0.796/0.451) under scikit-learn 1.9.0 (the version it was pickled with) and identically to six decimal places under 1.9.1 (the version drift this lock caught). The reported headline numbers are confirmed as the locked artifact's actual output, not an assumption.

## Corrections for `phase1-v1.1` (shipped-threshold bug)

AUROC and AUPRC are threshold-free and unaffected by this bug. Every error-rate number was computed at classification threshold 0.5, not the shipped 0.382, and has been recomputed:

- Full-population error: 24.93% (was 20.44%)
- Retained error at 80% coverage (referring the 20% most uncertain): 17.30% (was 15.81%)
- Referred (bottom 20%) error: 55.50% (was 38.99%)
- Refer-vs-Predict gap: 38.21 points (was 23.18)
- Chemicals per arm for 80% power at the observed gap: 19 (was 45). The gap grew under the correction, so the panel requirement shrank; the existing ~200-chemical / 90-enriched design remains comfortably overpowered.

The referral SET itself (which chemicals get flagged as uncertain) is unaffected by this bug, since it ranks by margin from 0.5, independent of the classification threshold used afterward to compute error rates. This raised a real question: should the referral signal itself be centered at the shipped 0.382 threshold instead of 0.5? Tested directly rather than assumed: margin-from-0.382 is worse than margin-from-0.5 at every coverage level (error 18.06/19.07/20.96% at 70/75/80% coverage, vs. 11.52/14.30/17.30% for margin-from-0.5). Rank correlation between margin-from-0.382 and model_disagreement drops to 0.70 (vs. 1.0000 for margin-from-0.5), confirming the original rank-identity finding is a property of both signals being naturally centered at 0.5, not an artifact of the classification-threshold bug. Margin-from-0.5 remains the correct primary referral signal despite the classification threshold being 0.382.

**Attribution note:** margin-from-0.5 as the optimal reject rule is Chow's classical result (Chow, 1970, *IEEE Transactions on Information Theory*, 16(1), 41-46), not a novel finding of this project. Chow's optimality is proven for exactly known posterior probabilities; our contribution is the empirical test that it still holds for probabilities estimated by a Random Forest under scaffold shift, which is the regime where the formal guarantee does not automatically apply. State it this way in any write-up: cite Chow for the principle, claim only the verification.

## Test-set reuse history (adaptive-leakage position, 2026-12-25)

The 1,091-chemical scaffold-test set was never used to fit model parameters. It has, across this project, been used repeatedly to choose among modeling decisions, which is a real but different kind of leakage worth naming plainly rather than leaving implicit:

1. Model family selection (random forest chosen over logistic regression, XGBoost, Chemprop) was based on test-set AUROC.
2. The shipped classification threshold (0.382) was chosen from the test set's sensitivity/specificity tradeoff.
3. The primary referral signal (margin from 0.5) was chosen by comparing six candidate signals' area-under-risk-coverage-curve on this same test set.
4. Conformal coverage, the cytotoxicity-negative subset check, the toxicophore/SHAP analysis, the calibration/ECE check, and today's retained confusion matrices and Criterion B design work all draw on this same 1,091 chemicals again.
5. Every external comparator (Chung et al. CCR, Deep-PK AUROC/FOR, the AUPRC bootstrap floor) is also benchmarked against this same set.

None of this fit model weights to the test set. All of it used the test set to pick among candidate choices (which model, which threshold, which referral signal), which is a narrower but still real form of test-set reuse: headline numbers from a set that has informed this many decisions carry some optimistic bias from the cumulative selection process, even where any one comparison looks clean on its own. The clearest instances (margin referral beating similarity-based methods by bootstrap-significant margins) are unlikely to be artifacts of this reuse, since the effect sizes are large and consistent across coverage levels. Narrower calls made from this same set (the exact 0.382 cutoff, the exact referral-rate choice) are more exposed to it.

This is the honest answer to "how has the 1,091-chemical set been used across development": repeatedly, for selection, not for fitting, and the prospective Aim 2 panel is the first population this project has not already looked at. That is the real argument for treating the panel as the definitive external test, independent of whether a compatible external MMP dataset exists.

## Reproducing a prediction

```
pip install -r requirements_inference.txt
python3 scripts/predict_cli.py --smiles "<SMILES>"
```

Output conforms to `schemas/mitotox_report_schema.json`. See `Dockerfile` for a containerized version of the same thing.
