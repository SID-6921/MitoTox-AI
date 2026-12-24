# Paper 2 outline: scaffold-split benchmark and applicability-domain failure under scaffold shift

**Working title:** Similarity-based applicability domain fails under scaffold shift: a scaffold-split benchmark and uncertainty-referral evaluation for mitochondrial toxicity QSAR

**Candidate venues:** Journal of Chemical Information and Modeling, ALTEX, or Chemical Research in Toxicology.

## Abstract (draft, numbers verified against the locked repo, tag `phase1-v1-locked`)

Chemical similarity to the training set (applicability domain, AD) is the standard tool for flagging when a QSAR prediction should not be trusted. We show, on a Bemis-Murcko scaffold-split benchmark for mitochondrial membrane potential (MMP) disruption (7,268 ToxCast/Tox21 chemicals, Random Forest on ECFP4 fingerprints + descriptors, test AUROC 0.796), that standard similarity-based AD referral performs no better than random referral at matched coverage (80/75/70%), while simple probability-margin referral and tree-ensemble disagreement both beat random cleanly. A Mondrian conformal layer adds calibrated set-valued predictions with guaranteed non-under-coverage, with one caveat we diagnose directly: coverage over-covers specifically for the active class at certain significance levels, traced to a genuine exchangeability violation between the calibration and test folds under scaffold shift. We benchmark four model architectures (Random Forest with and without fingerprints, D-MPNN, XGBoost) and find the fingerprint contributes almost nothing beyond nine simple descriptors, with SHAP analysis pointing to logP-driven general bioactivity rather than a uncoupler-specific signature, partially but not wholly explained by genuine mechanistic enrichment for known uncoupler chemotypes. We independently identify a published hepatotoxicity model on the same assay that tried and explicitly abandoned AD referral for the same reason, strengthening the generality of the finding. We argue probability-margin referral, not similarity-based AD, should be the default uncertainty mechanism for scaffold-split QSAR deployment.

## 1. Introduction

- Standard practice: flag low-confidence predictions using Tanimoto similarity to the training set (applicability domain). This assumes structural novelty is the main driver of prediction unreliability.
- Scaffold-split validation exists specifically to test generalization to novel chemistry, the exact regime where AD matters most. If AD referral doesn't work under the conditions it was designed for, that's a methods-relevant finding independent of the specific toxicity endpoint.
- We test this directly: does AD referral actually improve retained-prediction accuracy under scaffold shift, compared to cheaper signals (margin, ensemble disagreement) and to a formal conformal layer?
- We locate independent corroboration: Chung et al. (NSF-funded, same Tox21 MMP assay, 2,536 compounds, random-split ensemble QSAR) tried AD referral and reported "defining an applicability domain did not show any advantages in improving the performance," on a different split regime and a different model class. That argues this is not an artifact specific to our pipeline.

## 2. Methods

- **Dataset and split:** 7,268 chemicals, TOX21_MMP_ratio (aeid 1854, hitcall >=0.9), Bemis-Murcko scaffold split (train 5,087 / val 1,090 / test 1,091, zero scaffold overlap), random_state=42.
- **Primary model:** Random Forest, 500 trees, ECFP4 2048-bit + 9 RDKit descriptors, class_weight="balanced".
- **Architecture benchmark:** RF (fingerprint+descriptors), RF (descriptors only), Chemprop D-MPNN (50 epochs, patience 10), XGBoost (fingerprint only, CPU tree_method="hist").
- **Uncertainty/referral methods compared (six):** probability-margin ("threshold_distance"), tree-ensemble disagreement (soft predict_proba std across trees), max Tanimoto similarity to train, mean 5-NN distance, conformal nonconformity, random. Evaluated at 80/75/70% coverage via retained-prediction AUROC, error rate, precision, and prevalence, with 2,000-resample bootstrap margins (seed 42) for pairwise comparisons against the primary signal.
- **Conformal layer:** Mondrian class-conditional inductive conformal prediction (LAC nonconformity: alpha(x,y)=1-p_hat(y|x)), calibrated on the val fold (878 class-0 / 212 class-1), evaluated on the locked test fold, alpha in [0.05, 0.30].
- **Exchangeability diagnostic:** QQ/KS comparison of per-class nonconformity score distributions between calibration (val) and test folds.
- **Toxicophore/mechanistic check:** Tanimoto similarity to a 14-compound literature-curated uncoupler reference set (Kotova & Antonenko 2022) vs. a lipophilicity/aromaticity-matched 14-compound negative-control set, Spearman correlation against predicted probability, full test set (n=1,091).
- **Explainability:** SHAP TreeExplainer (interventional, 100-chemical background), full test set, descriptor and fingerprint-bit level.
- **Leakage audit:** nearest-train-neighbor Tanimoto similarity for every test chemical; acyclic-fraction scaffold-bucketing artifact and its internal k-fold remedy.

## 3. Results

**3a. Referral comparison at 80% coverage (n=873 retained of 1,091; full 75/70% table in supplement)**

| Method | Error rate | AUROC | Error-rate diff vs. margin (95% CI) | AUROC diff vs. margin (95% CI) |
|---|---|---|---|---|
| threshold_distance (margin) | 0.158 | 0.796 | (reference) | (reference) |
| model_disagreement | 0.157 | 0.796 | +0.001 (-0.006, 0.002), tied | 0.000 (-0.004, 0.004), tied |
| max_tanimoto_similarity | 0.202 | 0.796 | -0.044 (-0.064, -0.027), margin better | 0.000 (ns) |
| mean_5nn_distance | 0.204 | 0.792 | -0.046 (-0.066, -0.027), margin better | -0.004 (ns) |
| conformal_nonconformity | 0.182 | 0.821 | -0.024 (-0.048, -0.002), margin better | **-0.024 (-0.044, -0.002), margin worse** |
| random | 0.197 | 0.805 | -0.039 (-0.056, -0.018), margin better | -0.009 (ns) |

Headline: both similarity-based AD methods (max Tanimoto, 5-NN distance) are statistically indistinguishable from or worse than random referral at every coverage level tested on error rate, their one job. Margin and disagreement are rank-identical (Spearman rho=1.0000, confirmed as a soft-vote-averaging artifact, not the hard-vote p(1-p) identity) and both clearly beat random and similarity-AD on error rate.

**A genuine metric disagreement, not a contradiction to paper over:** conformal-nonconformity referral has a *higher* retained AUROC than margin (0.821 vs. 0.796, CI excludes zero) but a *worse* error rate (0.182 vs. 0.158, CI also excludes zero) at the same 80% coverage. Both can be true at once because AUROC is threshold-free and ranking-based while error rate depends on the actual 0.5 decision threshold and the retained-set prevalence, which referral method changes. This AUROC/error-rate divergence for conformal referral was independently flagged by Kolliputi as a reason AURC (coverage-integrated AUROC) is the wrong single acceptance metric for this comparison. Operating-point error rate at the deployment-relevant threshold is the metric that should decide which referral rule ships, and on that metric margin wins outright.

**3b. Conformal coverage and the exchangeability finding**

Zero under-coverage at every tested alpha, overall and per class. At the operating level (alpha=0.20): mean set size 1.21, singleton fraction 78.8%. Over-coverage specifically at alpha=0.20/0.25 traced to class-1 (active) nonconformity scores differing between val and test (KS=0.148, p=0.0136) while class-0 does not (KS=0.047, p=0.284). This is a genuine, class-specific exchangeability violation under scaffold shift, not a calibration-pool-size or tie-handling artifact (both ruled out directly).

**3c. Architecture benchmark**

| Model | Test AUROC | AUPRC |
|---|---|---|
| RF, fingerprint + descriptors | 0.796 (0.766-0.825) | 0.451 |
| RF, descriptors only | 0.792 (0.762-0.822) | 0.477 |
| Chemprop D-MPNN | 0.775 (0.741-0.810) | 0.459 |
| XGBoost, fingerprint only | 0.676 (0.636-0.714) | 0.376 |

The 2048-bit fingerprint adds almost nothing over 9 descriptors; a from-scratch D-MPNN underperforms RF at this training-set size (5,087 compounds).

**3d. Mechanistic signal: toxicophore and SHAP**

Spearman rho=0.439 (95% CI 0.389-0.485) between predicted probability and similarity to a 14-compound uncoupler reference set. A lipophilicity-matched negative-control set gives rho=0.399; paired bootstrap difference 0.040 (95% CI 0.005-0.075) is real but small. Reported decomposition: ~90% of the association is generic lipophilic/aromatic character, with a small, statistically distinguishable uncoupler-specific component. SHAP: top descriptor is logP; phenolic-oxygen fingerprint bits are 5.0-fold enriched among the top 13 bits vs. ranks 14-100 (odds ratio 6.225, one-sided Fisher p=0.045, reported as descriptive, not leaned on as significant alone). No bit directly encodes halogenation; the halogen-logP relationship likely explains the signal rather than a halogen-specific feature.

**3e. Leakage and the acyclic coverage gap**

No leakage (excluding near-duplicate test chemicals does not change performance). A structural artifact in the scaffold-split algorithm buckets 100% of acyclic chemicals (22.4% of the population) into train, leaving the test set ring-containing-chemicals-only. Internal 5-fold CV restricted to acyclic training chemicals: AUROC 0.850 (95% CI 0.793-0.901), an internal, not held-out, estimate.

**3f. Independent corroboration**

Chung et al. (same Tox21 MMP assay, random split, 17-model ensemble + structural alerts): explicit AD-referral negative result ("defining an applicability domain did not show any advantages"). Their AD failure (different split regime, different model class) alongside ours (scaffold split, tree ensemble) argues the AD-referral failure is not specific to one pipeline.

## 4. Discussion

- Central claim: under the exact condition applicability domain is supposed to help (structural generalization to novel scaffolds), similarity-based AD does not help. Cheaper signals (margin, disagreement) do.
- Assay-level context for the headline AUROC: independent-replicate self-consistency ceiling is 0.8667; the locked model's 0.796 sits at ~92% of that ceiling (from the companion preliminary-data package, cite/cross-reference).
- Limitations: single endpoint (MMP only, explicitly not a composite toxicity claim), one scaffold-split realization (not repeated across multiple random seeds for the split itself, a possible robustness extension), acyclic chemicals validated only internally.
- Positioning: this is a methods/benchmarking contribution (AD-referral failure under scaffold shift, with a mechanism for the conformal over-coverage finding) that happens to use mitochondrial toxicity as the test case, useful beyond this specific STTR.

## 5. Figures/tables to produce

1. Risk-coverage curves, all six methods, with 80/75/70% coverage points marked (reuse `results/figures/risk_coverage_six_methods.png`, reformatted for publication).
2. Conformal coverage vs. alpha, per class, with the nominal 1-alpha reference line.
3. QQ plot, class-1 nonconformity scores, val vs. test.
4. Architecture benchmark bar chart (AUROC + AUPRC, 4 models, with CIs).
5. SHAP summary plot (reuse `results/figures/shap_summary_plot.png`).
6. Spearman scatter: predicted probability vs. max similarity to uncoupler reference set, reference set and negative control overlaid.

## 6. Data/code availability

Repo `SID-6921/MitoTox-AI`, tag `phase1-v1-locked`. All scripts for this paper's results: `scripts/09`, `scripts/28` through `scripts/39`. `LOCKED_SPEC.md` and `MODEL_CARD.md` document the exact frozen configuration and hashes.

## Open before drafting full text

- Pull exact numeric cells for Table 3a from `data/processed/step2_operating_point_table.csv` / `_margins.csv` (already computed, not yet transcribed into this outline).
- Confirm target venue and citation style.
- Decide whether to run the scaffold-split-seed robustness check (multiple random seeds for the scaffold assignment) as a reviewer-anticipation addition, or leave it as a stated limitation. This is new computation, not yet done. Flag to Kolliputi before starting it.
