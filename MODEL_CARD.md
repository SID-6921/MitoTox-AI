# Model Card: MitoTox AI, MMP Disruption Classifier (Phase I)

Lock version: `phase1-v1.1` (2026-12-24, supersedes `phase1-v1` same day; see `LOCKED_SPEC.md` version history). See `thresholds_locked.json` and `LOCKED_SPEC.md` for the exact frozen configuration this card describes.

## Model details

- Developed by Nexara Solutions LLC (NIH STTR Phase I), PI Narasaiah Kolliputi.
- Random Forest classifier, 500 trees, `class_weight="balanced"`, `random_state=42`.
- Input: ECFP4 2048-bit Morgan fingerprint + 9 RDKit descriptors (molecular weight, logP, TPSA, H-bond donors/acceptors, rotatable bonds, aromatic ring count, heavy atom count, fraction sp3 carbon).
- Output: predicted probability of TOX21_MMP_ratio activity (hitcall >= 0.9), plus a margin-based referral flag and a Mondrian conformal prediction set.
- Trained with scikit-learn 1.9.0. Model artifact: `models/scaffold_random_forest.joblib`, SHA-256 `a03d0b6ee472493d1cbfa7dc65ba99304b98f2dbda974550a0831ab8b9070c0c`.

## Intended use

Screening-stage liability prediction for mitochondrial membrane potential (MMP) disruption, to prioritize which chemicals in a candidate set warrant follow-up mitochondrial toxicity testing. **Single phenotype only**: this is not a composite mitochondrial-toxicity score and does not predict respiration, ROS, or ATP depletion endpoints.

Not intended for: regulatory submission, standalone go/no-go decisions without human review, or chemicals the applicability-domain flags (acyclic, organometallic) without added scrutiny.

## Training data

7,268 chemicals from EPA ToxCast/Tox21 invitrodb (TOX21_MMP_ratio assay, aeid 1854), Bemis-Murcko scaffold-split: train 5,087 / val 1,090 / test 1,091, zero scaffold overlap between splits. Base active rate ~15.9% (hitcall >= 0.9).

## Evaluation results (locked scaffold-test set, n=1,091)

| Metric | Value |
|---|---|
| AUROC | 0.796 (independently recomputed: 0.7955) |
| AUPRC | 0.451 |
| AUROC, random split (for reference, not the deployed split) | 0.892 |
| Assay self-consistency ceiling (independent-replicate AUROC) | 0.8667 |
| MMP AUROC within cytotoxicity-negative subset | 0.777 (95% CI 0.727–0.823) |

The scaffold-split number (0.796) is the one that matters for deployment: it measures generalization to chemically novel scaffolds, not to near-duplicates of training compounds. Replicate concordance (0.8667) indicates a practical ceiling near that value, not a proven bound, since it estimates assay reproducibility and a model predicting true underlying activity could in principle exceed it. The locked model's headroom above the deployed number is about 0.07 AUROC points.

## External comparator

Chung et al. (2024, *Journal of Hazardous Materials*, PMID 38677119) built a 17-model QSAR ensemble on the same Tox21 MMP assay (random five-fold split, not scaffold-based), consensus CCR 0.84 on cross-validation, degrading to CCR 0.56-0.74 on external validation. At the model's actual shipped decision threshold (0.382, not the naive 0.5 default), our CCR is 0.734 scaffold-split and 0.812 random-split, computed from `data/processed/step2_predictions.csv`. Our scaffold-split number sits just below the top of their external-validation range (0.734 against a ceiling of 0.74), not in the middle of it (an earlier comparison using the 0.5 default, CCR 0.633, understated this). Predictive accuracy is close between the two approaches; it is not the basis on which this engine differentiates itself. The differentiator is the referral rule: Chung et al. tested and explicitly abandoned applicability-domain referral for their model, we tested six referral signals and found one (probability margin) that reliably beats random and similarity-based referral at matched coverage, independently corroborating their negative result on a different split regime and model class.

Deep-PK (Myung, de Sa, Ascher 2024, *Nucleic Acids Research* 52(W1):W469-W475, DOI 10.1093/nar/gkae254) returns a free SR-MMP call for any structure, our exact endpoint. Scoring our 1,091 test chemicals through its public API naively favoured it (AUROC 0.857 vs. our 0.795), but 428 of 1,090 matched chemicals (39%) proved canonically identical to compounds in Deep-PK's own published training/validation split, caught by checking their published splits before reporting this. On the 662 chemicals genuinely absent from Deep-PK's training data: Deep-PK AUROC 0.786 vs. our 0.767 (gap not resolvable at this sample size, paired z <= 1.74); CCR runs the other way, ours 0.709 vs. their 0.672, but CCR shifts by more than 0.1 with the operating threshold alone, so neither CCR number is claimed as decisive. A free tool and ours are indistinguishable on discrimination at this sample size.

Checked whether the 428 overlapping chemicals are simply easier chemicals in general, not only easier for Deep-PK: on our own model, scored by the same overlap/non-overlap split, AUROC is 0.848 on the 428 overlap chemicals vs. 0.767 on the 662 non-overlap chemicals (bootstrap diff +0.081, 95% CI [0.021, 0.140], excludes zero), so yes, they are measurably easier for us too, not only for Deep-PK. Error rate at the shipped 0.382 threshold is not resolvably different between the two groups (bootstrap CI for the difference includes zero). Reading: part of what makes a chemical land in a large public training set (common scaffold, well-represented chemotype) likely also makes it easier to rank correctly in general, so the naive 0.857-vs-0.795 comparison was inflated by both memorization and a genuine, non-Deep-PK-specific difficulty difference. This does not change the fair, leakage-free 662-chemical comparison above, which remains the number to cite.


## Uncertainty and referral

- Primary referral signal: margin from the probability midpoint (`|p - 0.5|`), independent of the shipped 0.382 classification threshold above. This is Chow's optimal reject rule (Chow, 1970, "On Optimum Recognition Error and Reject Tradeoff," *IEEE Transactions on Information Theory*, 16(1), 41-46), not a novel signal of ours; Chow's result is proven for exactly known posterior probabilities, a guarantee that does not formally extend to probabilities estimated from a Random Forest under scaffold shift. Our contribution is the empirical test of whether it still holds here: at 80% coverage this beats random referral and Tanimoto-similarity applicability-domain referral (bootstrap CIs exclude zero), and is rank-identical with ensemble-disagreement referral (Spearman rho=1.0000). Tested directly rather than assumed: a referral signal centered on the shipped 0.382 threshold instead of 0.5 performs worse at every coverage level (70/75/80%: 18.06/19.07/20.96% error vs. 11.52/14.30/17.30% for margin-from-0.5), and its rank correlation with ensemble disagreement drops to 0.70. Chow's rule, not a threshold-matched alternative, remains the empirically better referral signal under estimation error and scaffold shift.
- Conformal layer: Mondrian class-conditional inductive conformal prediction (LAC nonconformity), calibrated on the val fold. Zero under-coverage at every tested alpha (0.05-0.30), overall and per class, conservative, never anti-conservative, on the locked test set. At the operating level (alpha=0.20): mean prediction-set size 1.21, singleton fraction 78.8%.
- Known caveat: class-1 (active) nonconformity scores differ significantly between the val calibration pool and the test set under scaffold shift (KS=0.148, p=0.0136). Coverage should be re-estimated on prospective data, not assumed to transfer.
- **Calibration, computed for the first time (2026-12-24): fails the stated Go/No-Go.** Expected Calibration Error is 0.1004 (10 equal-width bins and 10 equal-frequency bins agree), against a stated requirement of 0.05 or below. Calibration slope (logistic regression of label on logit predicted-probability) is 1.41 (95% CI 1.17-1.65), against a stated requirement of 0.9 to 1.1; the CI does not overlap the acceptable range. Brier score is 0.148, against a no-skill (prevalence-only) Brier of 0.166, a modest real improvement that does not by itself indicate good calibration. The model discriminates well (AUROC 0.796) but its raw probability outputs are not well-calibrated in the absolute sense this Go/No-Go criterion demands. Neither number had been computed before this check; both were carried in the aims page as stated requirements without a result behind them. This needs a decision before the engine re-locks: recalibrate (e.g. Platt scaling or isotonic regression on the val fold) before shipping, or revise the stated Go/No-Go to match what is actually achievable, or treat this as an open item to resolve in Aim 1 rather than an already-met criterion.

## Toxicophore recovery (mechanistic plausibility check)

Predicted probability correlates with Tanimoto similarity to a 14-compound literature-curated reference set of known uncouplers/protonophores (Spearman rho=0.439, 95% CI 0.389–0.485, n=1,091). A lipophilicity/aromaticity-matched negative-control set of non-uncouplers gives rho=0.399, roughly 90% of the association shared with generic lipophilic aromatic character, with a small but statistically distinguishable uncoupler-specific component on top (paired bootstrap diff 0.040, 95% CI 0.005-0.075).

SHAP analysis (TreeExplainer, full test set): top descriptor by mean |SHAP| is logP; top fingerprint bits are phenolic-oxygen environments (5-fold enriched among the top 13 bits vs. ranks 14–100, odds ratio 6.225, one-sided Fisher p=0.045 — reported as descriptive enrichment, not a significant result on its own). No bit encodes halogenation directly; the halogen-logP relationship most likely explains the signal rather than a halogen-specific feature.

## Known limitations

- **Acyclic chemicals**: 22.4% of the training population (1,626/7,268) has no Bemis-Murcko ring scaffold and was entirely absorbed into the training split by the scaffold-split algorithm. The test set contains zero acyclic compounds, so 0.796 is ring-containing-chemicals-only performance, and the locked model's own acyclic performance is unknowable in principle since every acyclic chemical sits in its training set. A 5-fold cross-validation of the *pipeline* (not the locked engine itself; five fresh models were retrained to produce this estimate) restricted to acyclic chemicals gives precision-recall lift over no-skill of 10.5-fold (prevalence 4.12%, 67 of 1,626 active, AUPRC 0.433), against 2.1-fold for the main deployed model on its own test-set prevalence (21.08%, 230 of 1,091 active, AUPRC 0.451). Raw AUROC (0.850 acyclic vs. 0.796 deployed) is not a valid head-to-head here since the two subpopulations have very different prevalence; precision-recall lift over no-skill is the correct comparison.
- **Organometallics**: 1.85% of clean chemicals (149/8,058) contain both carbon and a metal atom. Fingerprint/descriptor representations handle these poorly; no dedicated handling exists.
- **Stereoisomers**: fingerprints are computed without chirality awareness, so stereoisomers are feature-indistinguishable. One val/test pair shares an achiral skeleton, a small calibration-test overlap.
- **Label noise**: pairwise agreement across independent repeat screens is 93.1% (kappa 0.76), indicating a practical ceiling near this value rather than a proven bound on achievable discrimination.
- **No matched-cytotoxicity-control rerun**: the ideal specificity check (against `TOX21_MMP_viability`, the assay's own paired viability control) is blocked on an EPA data-host outage; the reported cytotoxicity-negative-subset AUROC (0.777) uses a different, non-matched cytotoxicity assay as a provisional control.

## Ethical considerations

Predictions inform chemical safety screening prioritization, not direct human exposure decisions. False negatives (missed liabilities) carry more downstream risk than false positives in this use case; the referral mechanism exists to route low-confidence predictions to human review rather than to let the model decide silently in its weakest region.
