# Similarity-Based Applicability Domain Fails Under Scaffold Shift: A Benchmark and Uncertainty-Referral Evaluation for Mitochondrial Toxicity QSAR

Siddhardha Nanda^1^, Narasaiah Kolliputi^2^

^1^Department of Biomedical Engineering, Columbia University, New York, NY

^2^Nexara Solutions LLC, [address placeholder]

Corresponding author: Siddhardha Nanda, sn3199@columbia.edu

## Abstract

Chemical similarity to the training set, the applicability domain (AD), is the standard tool used to flag when a quantitative structure-activity relationship (QSAR) prediction should not be trusted. We tested this assumption on a Bemis-Murcko scaffold-split benchmark for mitochondrial membrane potential (MMP) disruption, built from 7,268 ToxCast and Tox21 chemicals (Random Forest on Morgan fingerprints and physicochemical descriptors, test AUROC 0.796). Standard similarity-based AD referral performed no better than random referral at matched coverage levels of 80, 75, and 70 percent, while a simple probability-margin referral rule and tree-ensemble disagreement both outperformed random referral with confidence intervals that excluded zero. A Mondrian conformal prediction layer added calibrated, set-valued predictions with guaranteed non-under-coverage at every tested significance level, with one notable exception we diagnose directly: coverage over-covers specifically for the active class at certain significance levels, which we trace to a genuine exchangeability violation between the calibration and test folds induced by scaffold shift. A four-architecture benchmark showed that a 2,048-bit fingerprint contributes almost nothing beyond nine simple molecular descriptors, and explainability analysis (SHAP) points toward logP-driven general bioactivity rather than an uncoupler-specific chemical signature, though a small but statistically distinguishable uncoupler-specific component is present. We independently identified a published hepatotoxicity model on the same assay that attempted and explicitly abandoned applicability-domain referral for the same reason, strengthening the generality of this finding beyond our own pipeline. We conclude that probability-margin referral, not similarity-based applicability domain, should be the default uncertainty mechanism for scaffold-split QSAR deployment.

**Keywords:** applicability domain, scaffold split, uncertainty quantification, conformal prediction, QSAR, mitochondrial toxicity, ToxCast

## 1. Introduction

A chemical structure-activity model is only as useful as its ability to signal when it does not know. The standard tool for this is the applicability domain, typically operationalized as a chemical similarity measure, most often Tanimoto similarity on a molecular fingerprint, between a query chemical and the training set. The underlying assumption is intuitive: a prediction for a chemical structurally close to training examples should be more reliable than a prediction for a chemical far from anything the model has seen.

Scaffold-split validation exists precisely to stress-test generalization to novel chemistry, which is also the exact regime in which applicability domain is supposed to matter most. If similarity-based AD referral fails to improve retained-prediction accuracy under the conditions it was designed for, that is a methods-level finding independent of the specific toxicity endpoint being modeled, and one with direct consequences for how uncertainty should be communicated in any deployed QSAR tool.

We test this directly on a scaffold-split benchmark for mitochondrial membrane potential disruption, comparing similarity-based applicability domain against cheaper alternatives, including a simple probability-margin signal, tree-ensemble disagreement, and a formal conformal prediction layer. We further locate independent corroboration in the literature: Chung and colleagues, building a hepatotoxicity QSAR ensemble on the same Tox21 MMP assay, tested an applicability-domain referral rule and explicitly reported that it did not improve performance (Chung et al., 2024). Their result used a random data split and a different model class from ours, which argues that the applicability-domain failure we observe is not an artifact specific to our own pipeline.

This paper makes four contributions. First, a direct, matched-coverage comparison of six referral signals on a scaffold-split benchmark, showing similarity-based applicability domain performs no better than random referral. Second, a diagnosed mechanism for a genuine exchangeability violation that affects conformal prediction coverage under scaffold shift. Third, a four-architecture benchmark showing that a large binary fingerprint adds little over simple descriptors for this endpoint. Fourth, a mechanistic interpretability analysis that decomposes how much of the model's apparent chemical signal reflects a genuine uncoupler-specific chemotype versus generic lipophilic, aromatic character.

## 2. Methods

### 2.1 Dataset and split

The dataset comprises 7,268 chemicals with a measured TOX21_MMP_ratio hit call (EPA ToxCast assay endpoint identifier aeid 1854), with activity defined as a continuous hit call of 0.9 or greater. Chemicals were partitioned using a Bemis-Murcko scaffold split rather than a random split, so that no scaffold appears in more than one partition (train 5,087, validation 1,090, test 1,091 chemicals), using a fixed random seed of 42.

### 2.2 Primary model

The primary classifier is a Random Forest with 500 trees and balanced class weighting, using a 2,048-bit ECFP4 Morgan fingerprint concatenated with nine RDKit physicochemical descriptors (molecular weight, calculated logP, topological polar surface area, hydrogen bond donor and acceptor counts, rotatable bond count, aromatic ring count, heavy atom count, and fraction of sp3 carbons).

### 2.3 Architecture benchmark

We compared four model architectures on the identical scaffold split: the primary Random Forest described above; a Random Forest using only the nine descriptors, with the fingerprint removed; a directed message-passing neural network (Chemprop D-MPNN, 50 training epochs, early-stopping patience of 10 epochs); and an XGBoost classifier using the fingerprint alone, trained on CPU with histogram-based tree construction.

### 2.4 Uncertainty and referral methods

We compared six referral signals for flagging low-confidence predictions: probability margin (absolute distance of the predicted probability from 0.5), tree-ensemble disagreement (standard deviation of per-tree soft probability estimates), maximum Tanimoto similarity to the training set, mean distance to the five nearest training-set neighbors, conformal nonconformity score, and a random control. Each method was evaluated by retaining the most confident 80, 75, and 70 percent of test-set predictions by that method's own ranking, then computing retained-set AUROC, error rate at the default 0.5 threshold, precision, and active-class prevalence. Pairwise comparisons against the margin method used a 2,000-resample bootstrap (fixed seed of 42) to generate 95 percent confidence intervals on the difference in error rate and AUROC.

### 2.5 Conformal prediction layer

We implemented Mondrian class-conditional inductive conformal prediction using the least ambiguous set-valued classifier (LAC) nonconformity score, alpha(x, y) = 1 minus the model's predicted probability of label y. Separate calibration pools were built per class from the validation fold (878 inactive, 212 active chemicals) and applied to generate prediction sets on the locked test fold across significance levels alpha from 0.05 to 0.30.

### 2.6 Exchangeability diagnostic

To investigate anomalous coverage behavior at specific significance levels, we compared the distribution of nonconformity scores between the validation (calibration) fold and the test fold, separately per class, using the Kolmogorov-Smirnov two-sample test and quantile-quantile visual comparison.

### 2.7 Mechanistic signal analysis

We assembled a 14-compound literature-curated reference set of documented uncouplers and protonophores (Kotova & Antonenko, 2022), with structures retrieved from PubChem, and computed each test-set chemical's maximum Tanimoto similarity to this reference set. We additionally assembled a 14-compound negative-control set of lipophilic aromatic chemicals with no documented uncoupling activity, matched to the reference set on mean logP and mean aromatic ring count. We computed the Spearman rank correlation between each test-set chemical's model-predicted probability and its similarity to each of the two reference sets, across the full test set (n = 1,091), with a paired bootstrap test (2,000 resamples) comparing the two correlations directly.

### 2.8 Explainability

We computed SHAP values using TreeExplainer in interventional mode, with a 100-chemical background sample drawn from the training set, across the full test set, at both the descriptor level and the individual fingerprint-bit level.

### 2.9 Leakage audit

We computed the Tanimoto similarity of every test-set chemical to its nearest neighbor in the training set and examined whether excluding highly similar test chemicals changed reported performance. We separately audited the scaffold-split algorithm's handling of acyclic chemicals, which lack a Bemis-Murcko ring scaffold, and ran a five-fold cross-validation restricted to the acyclic training chemicals to produce an internal performance estimate for this subpopulation.

## 3. Results

### 3.1 Referral comparison

Table 1 reports the six-method comparison at 80 percent coverage (873 of 1,091 test chemicals retained); the complete 75 and 70 percent coverage results are provided in the supplement.

**Table 1.** Referral method comparison at 80 percent coverage.

| Method | Error rate | AUROC | Error-rate difference vs. margin (95% CI) | AUROC difference vs. margin (95% CI) |
|---|---|---|---|---|
| Probability margin | 0.158 | 0.796 | reference | reference |
| Tree-ensemble disagreement | 0.157 | 0.796 | +0.001 (-0.006, 0.002) | 0.000 (-0.004, 0.004) |
| Maximum Tanimoto similarity | 0.202 | 0.796 | -0.044 (-0.064, -0.027) | 0.000 (not significant) |
| Mean 5-nearest-neighbor distance | 0.204 | 0.792 | -0.046 (-0.066, -0.027) | -0.004 (not significant) |
| Conformal nonconformity | 0.182 | 0.821 | -0.024 (-0.048, -0.002) | -0.024 (-0.044, -0.002) |
| Random | 0.197 | 0.805 | -0.039 (-0.056, -0.018) | -0.009 (not significant) |

Both similarity-based applicability domain methods, maximum Tanimoto similarity and mean five-nearest-neighbor distance, are statistically indistinguishable from or worse than random referral on error rate, which is the metric a referral rule is meant to improve. Probability margin and tree-ensemble disagreement are rank-identical across the entire test set (Spearman rho = 1.0000), which we confirmed arises because tree-ensemble disagreement in this implementation is computed from soft, averaged per-tree probability estimates rather than hard per-tree votes, making the two signals a near-monotone transformation of one another rather than independent estimators. Both outperform random and similarity-based referral on error rate with confidence intervals that exclude zero.

Conformal nonconformity referral presents a genuine metric disagreement rather than a contradiction. It achieves a higher retained AUROC than margin referral (0.821 versus 0.796, confidence interval excludes zero) but a worse error rate (0.182 versus 0.158, confidence interval also excludes zero) at the same 80 percent coverage. Both can be true simultaneously because AUROC is a threshold-free, ranking-based metric, while error rate depends on the model's actual decision threshold and the prevalence of the retained set, both of which shift depending on which chemicals a referral rule keeps. Because the decision of which referral rule to deploy ultimately depends on the error rate experienced at the real operating threshold, not an integrated ranking metric, we treat error rate as the decisive comparison and conclude that probability margin is the preferred referral signal.

### 3.2 Conformal coverage and the exchangeability finding

The conformal layer achieved zero under-coverage at every tested significance level, overall and within each class separately. At the chosen operating significance level of 0.20, mean prediction set size was 1.21 and 78.8 percent of test chemicals received a singleton prediction set. Coverage was conservative (over-covering, never under-covering) at every level, with the degree of over-coverage varying by significance level in a way that was not explained by calibration pool size or by tie-handling at the relevant nonconformity quantile, both of which we ruled out directly. Comparing the distribution of nonconformity scores between the validation and test folds, the inactive class showed no significant difference (Kolmogorov-Smirnov statistic 0.047, p = 0.284), but the active class showed a significant difference (Kolmogorov-Smirnov statistic 0.148, p = 0.0136), concentrated non-uniformly across the score range. This is a genuine, class-specific violation of the exchangeability assumption that underlies conformal prediction's coverage guarantee, induced by scaffold shift between the calibration and test folds for the minority, active class specifically.

### 3.3 Architecture benchmark

**Table 2.** Four-architecture comparison on the identical scaffold split.

| Model | Test AUROC (95% CI) | AUPRC |
|---|---|---|
| Random Forest, fingerprint and descriptors | 0.796 (0.766, 0.825) | 0.451 |
| Random Forest, descriptors only | 0.792 (0.762, 0.822) | 0.477 |
| Chemprop directed message-passing neural network | 0.775 (0.741, 0.810) | 0.459 |
| XGBoost, fingerprint only | 0.676 (0.636, 0.714) | 0.376 |

Removing the 2,048-bit fingerprint and retaining only the nine descriptors costs essentially nothing in AUROC (0.792 versus 0.796) and actually improves AUPRC (0.477 versus 0.451), indicating the fingerprint contributes little discriminative information beyond what simple physicochemical descriptors already capture at this training set size. A from-scratch directed message-passing neural network underperforms the Random Forest, plausibly reflecting the limited training set size (5,087 compounds) relative to what graph neural network architectures typically require to outperform simpler feature-based models.

### 3.4 Mechanistic signal: toxicophore recovery and explainability

Predicted probability correlated with similarity to the 14-compound uncoupler reference set at Spearman rho = 0.439 (95 percent confidence interval 0.389 to 0.485, n = 1,091). The lipophilicity-matched negative-control set produced a similar correlation, rho = 0.399. The marginal confidence intervals overlap substantially, but the correctly paired bootstrap comparison, which resamples the same chemicals and takes the difference each time rather than comparing the two intervals independently, shows a real though modest gap (difference 0.040, 95 percent confidence interval 0.005 to 0.075). We interpret this as showing that approximately 90 percent of the model's apparent association with uncoupler-like chemistry is shared with generic lipophilic, aromatic character, with a small but statistically distinguishable uncoupler-specific component present on top of that shared signal.

SHAP analysis across the full test set identified calculated logP as the descriptor with the largest mean absolute SHAP value. Among fingerprint bits, phenolic oxygen environments were enriched 5.0-fold among the top 13 most important bits relative to ranks 14 through 100 (odds ratio 6.225, one-sided Fisher exact p = 0.045). We report this as descriptive enrichment rather than a result to lean on given the small number of underlying events (3 of 13 top bits, 4 of 87 lower-ranked bits). No fingerprint bit among the most important directly encodes halogenation, despite many documented uncouplers being halogenated phenols; the model's apparent sensitivity to halogenated structures most likely operates through the correlated logP effect of halogenation rather than through a dedicated halogen-specific chemical feature.

### 3.5 Leakage audit and the acyclic coverage gap

Excluding test chemicals with high similarity to the nearest training-set chemical did not meaningfully change reported performance, which argues against memorization-driven leakage as an explanation for the model's test-set performance. We did identify a structural artifact in the scaffold-split algorithm: chemicals lacking a ring system collapse to a single, shared empty-string scaffold, and the greedy largest-group-first split assignment places all such chemicals into the training partition. This affects 1,626 of 7,268 chemicals (22.4 percent), meaning the reported test-set AUROC of 0.796 reflects performance on ring-containing chemicals only, and the locked model's own performance on acyclic chemicals is unknowable in principle, since every acyclic chemical sits in its training set.

To get any estimate at all, we ran a five-fold cross-validation of the modeling pipeline itself, not the locked engine, training five fresh models, each on the full non-acyclic training set plus four of the five acyclic folds, and evaluating on the held-out fifth. This produced a pooled AUROC of 0.850 (95 percent confidence interval 0.793 to 0.901, n = 1,626, 67 active chemicals, prevalence 4.12 percent). Comparing this raw AUROC against the deployed model's 0.796 is not a valid comparison, because the two evaluation sets have very different class prevalence (4.12 percent acyclic versus 21.08 percent on the deployed scaffold-split test set) and AUROC is sensitive to this kind of prevalence mismatch in how it is popularly interpreted. The defensible comparison is precision-recall lift over a no-skill classifier, which corrects for prevalence directly: 10.5-fold for the acyclic pipeline estimate (AUPRC 0.433 against a no-skill baseline of 0.0412) versus 2.1-fold for the deployed model on its own test set (AUPRC 0.451 against a no-skill baseline of 0.2108). By this corrected comparison, the pipeline's performance on acyclic chemicals is not just reassuring, it is a stronger result than the deployed model's own headline number, though it remains an internal estimate of the pipeline rather than a held-out estimate of the locked engine.

### 3.6 Independent corroboration

Chung and colleagues built a 17-model QSAR ensemble supplemented by 37 structural alerts on the same Tox21 MMP assay (2,536 compounds), using a random five-fold data split rather than a scaffold split. They separately tested an applicability-domain referral rule, defined by a consensus-probability exclusion band, and reported explicitly that "defining an applicability domain did not show any advantages in improving the performance of the current model in this study" (Chung et al., 2024). We read this narrowly, as a result about their model under their conditions, not as a general claim that applicability domain fails for every MMP model. That their negative result holds under a different split regime and an entirely different model class than ours is still informative: it argues our own applicability-domain failure is not an artifact specific to our particular pipeline, without claiming the broader question is settled across every possible model and split.

## 4. Discussion

The central finding is that under the exact condition applicability domain is supposed to help, generalization to structurally novel chemistry, similarity-based applicability domain does not help. Cheaper signals that require no explicit reference to chemical structure at all, probability margin and tree-ensemble disagreement, both outperform it cleanly. This is a methods-level result with implications beyond mitochondrial toxicity screening specifically: any QSAR deployment that relies on scaffold-split or otherwise structurally stratified validation should test, rather than assume, whether similarity-based applicability domain actually improves retained-prediction accuracy before adopting it as the default uncertainty mechanism.

The conformal prediction exchangeability finding adds a second, related caution. Formal conformal guarantees rely on the calibration and test distributions being exchangeable, an assumption that a scaffold split can violate specifically for the minority class, where fewer examples make a distributional shift both more likely to occur and harder to detect with standard diagnostics. The practical consequence is that reported conformal coverage from a scaffold-split validation should not be assumed to transfer unchanged to a genuinely prospective population; it should be re-estimated once prospective data become available, which we state as an explicit, carried-forward commitment in the companion preliminary-data engine's locked specification rather than a one-time caveat.

The architecture and mechanistic-signal results together suggest a more modest picture of what this class of model is actually learning than a surface reading of the headline AUROC might imply. A large binary fingerprint adds little over nine physicochemical descriptors, and roughly 90 percent of the model's apparent sensitivity to known uncoupler chemistry is shared with generic lipophilic, aromatic character rather than being uncoupler-specific. We regard this as an honest, useful finding rather than a disappointing one: it tells a user of this model what kind of chemical space its predictions should be trusted in, and what kind of structural novelty, beyond simple scaffold presence or absence, might still require additional scrutiny.

### 4.1 Limitations

This benchmark uses a single scaffold-split realization rather than repeating the split across multiple random seeds, which would quantify how sensitive these findings are to the particular scaffold partition chosen; we flag this as a natural robustness extension rather than present it as already addressed. The acyclic chemical subpopulation is validated only through an internal cross-validation estimate rather than genuine held-out performance, because the current data release contains no acyclic chemicals in the held-out test fold at all. This benchmark addresses a single toxicity phenotype, mitochondrial membrane potential disruption, and the findings here should not be read as general claims about applicability domain performance for other toxicity endpoints without separate testing.

## 5. Figures and tables

![Figure 1. Risk-coverage curves for all six referral methods.](figures/risk_coverage_six_methods.png)

**Figure 1.** Risk-coverage curves for all six referral methods, with 80, 75, and 70 percent coverage points marked explicitly.

![Figure 2. Mondrian conformal coverage vs. significance level, per class.](figures/paper2_fig2_conformal_coverage.png)

**Figure 2.** Conformal coverage as a function of significance level, plotted separately per class, with the nominal 1-minus-alpha reference line.

![Figure 3. QQ plot of class-1 nonconformity scores, validation vs. test fold.](figures/paper2_fig3_qq_plot.png)

**Figure 3.** Quantile-quantile plot comparing class-1 (active) nonconformity scores between the validation and test folds.

![Figure 4. Four-architecture benchmark on the identical scaffold split.](figures/paper2_fig4_archbench.png)

**Figure 4.** Architecture benchmark bar chart, AUROC and AUPRC with confidence intervals, across all four model architectures.

![Figure 5. SHAP summary plot across the full test set.](figures/shap_summary_plot.png)

**Figure 5.** SHAP summary plot across the full test set.

![Figure 6. Predicted probability vs. similarity to uncoupler reference and negative-control sets.](figures/paper2_fig6_toxicophore_scatter.png)

**Figure 6.** Scatter plot of predicted probability against maximum similarity to the uncoupler reference set, with the negative-control set overlaid for direct visual comparison.

## 6. Data and code availability

All data, model artifacts, and analysis scripts are available in the public repository `SID-6921/MitoTox-AI` at GitHub, under the tag `phase1-v1-locked`. The locked model, hash-committed analysis thresholds, model card, and frozen specification document are included in the same release. Relevant analysis scripts are numbered 9 and 28 through 39 in the `scripts/` directory of that repository.

## Data Availability Statement

All data and code supporting this study are publicly available at `https://github.com/SID-6921/MitoTox-AI`, tag `phase1-v1-locked`, as described in Section 6 above.

## Ethics Declaration

This study used only publicly available, de-identified, in vitro chemical screening data from EPA ToxCast and Tox21. No human or animal subjects were involved, and no new laboratory experiments were performed for this analysis.

## Author Contributions

Siddhardha Nanda conducted the computational analysis, drafted the manuscript, and verified all reported results against the underlying data. Narasaiah Kolliputi supervised the project, defined the scientific framing, and reviewed the manuscript.

## Conflict of Interest Statement

The authors declare no competing financial interests.

## Funding Acknowledgment

This work was supported by Nexara Solutions LLC as preliminary data development for an NIH Small Business Technology Transfer (STTR) Phase I application.

## References

Chung, E., Wen, X., Jia, X., Ciallella, H. L., Aleksunes, L. M., & Zhu, H. (2024). Hybrid non-animal modeling: A mechanistic approach to predict chemical hepatotoxicity. *Journal of Hazardous Materials*, 471, 134297. https://doi.org/10.1016/j.jhazmat.2024.134297

Kolliputi, N., & Nanda, S. (2026). MitoTox AI preliminary data engine, phase1-v1-locked [Software]. GitHub. https://github.com/SID-6921/MitoTox-AI

Kotova, E. A., & Antonenko, Y. N. (2022). Fifty years of research on protonophores: Mitochondrial uncoupling as a basis for therapeutic action. *Acta Naturae*, 14(1), 4-13. https://doi.org/10.32607/actanaturae.11610

U.S. Environmental Protection Agency. (2025). ToxCast and Tox21 high-throughput screening data, invitrodb release v4.3. https://doi.org/10.23645/epacomptox.6062623

*Note: the Chung et al. citation above was independently re-verified against the PubMed record (PMID 38677119, accessed via NCBI E-utilities) during this drafting pass. A complete literature review beyond these three directly relevant sources has not yet been performed; this draft cites only what has already been independently verified, rather than inventing additional references to fill out a conventional introduction's citation density.*
