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
- **True in silico prospective validation (Block E — closed negative)**: the original design compared the current (v4.3-derived) MMP chemical population against an earlier invitrodb release (v3.3, July 2020) to find chemicals "new" to testing since the model was built, intending to score those as a blinded prospective set. This does not work: v3.3's raw aeid=1854 pull (10,495 rows) and v4.3's (10,500 rows) are nearly identical in size, meaning EPA has not re-screened new chemicals on this assay between the two releases — v4.3 reprocesses the same 2020 screening batch rather than adding new chemical-assay pairs. There is no genuine "chemicals tested after the model was locked" population to use as a prospective test set from invitrodb alone. **Conclusion: in silico prospective validation via release-version comparison is not achievable with current EPA data for this endpoint.** Prospective validation, if pursued, needs either (a) a wet-lab-generated panel of chemicals not in invitrodb at all, or (b) a different EPA data source entirely. Recorded here as a genuine scope limitation, not a bug to fix.

## Reproducing a prediction

```
pip install -r requirements_inference.txt
python3 scripts/predict_cli.py --smiles "<SMILES>"
```

Output conforms to `schemas/mitotox_report_schema.json`. See `Dockerfile` for a containerized version of the same thing.
