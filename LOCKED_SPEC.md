# MitoTox AI Phase I — Locked Specification

Lock version: `phase1-v1`
Lock date: 2026-12-24
Repo: `SID-6921/MitoTox-AI`

This document freezes the Phase I preliminary-data engine. From this lock point forward, the artifacts below do not change without a new lock version and a written reason here. This is the reference point against which any prospective or external validation is measured.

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

## Reproducing a prediction

```
pip install -r requirements_inference.txt
python3 scripts/predict_cli.py --smiles "<SMILES>"
```

Output conforms to `schemas/mitotox_report_schema.json`. See `Dockerfile` for a containerized version of the same thing.
