# Mitochondrial Membrane Potential Disruption Does Not Predict Impaired Cellular Respiration in Held-Out Chemicals: A Retrospective Discordance Analysis

Siddhardha Nanda^1^, Narasaiah Kolliputi^2^

^1^Department of Biomedical Engineering, Columbia University, New York, NY

^2^Nexara Solutions LLC, [address placeholder]

Corresponding author: Siddhardha Nanda, sn3199@columbia.edu

## Abstract

Mitochondrial membrane potential (MMP) loss and impaired cellular respiration are both used as mitochondrial toxicity screening endpoints in New Approach Methodology (NAM) pipelines, and are often treated as interchangeable proxies for the same underlying liability. We trained a scaffold-split Random Forest classifier on TOX21_MMP_ratio (n = 7,268 ToxCast/Tox21 chemicals; test AUROC 0.796) and applied it to the subset of chemicals with independent Seahorse respirometry data (n = 253). Within chemicals the model had seen during training, apparent concordance with respiration hit calls looked reasonable (AUROC 0.552 to 0.672 across basal, maximal, and inhibited respiration endpoints). Restricted to the 100 chemicals genuinely held out of training, concordance drops to near chance (AUROC 0.470 to 0.558). The in-sample numbers were inflated by memorization, not genuine cross-phenotype signal. We report this honestly as a retrospective, hypothesis-generating finding: a power analysis shows n = 100 is underpowered to rule out a true discordance effect as large as AUC 0.60 to 0.65, so this result argues for prospective confirmation rather than standing on its own. We conclude that MMP and respiration should be modeled and validated as distinct mitochondrial toxicity phenotypes, not folded into one composite score.

**Keywords:** mitochondrial toxicity, membrane potential, cellular respiration, QSAR, ToxCast, Tox21, New Approach Methodologies

## 1. Introduction

Mitochondrial dysfunction is a recurring mechanism of chemical toxicity, and regulatory toxicology has increasingly turned to high-throughput in vitro assays to screen for it at scale. Two assay families dominate this effort. The first measures mitochondrial membrane potential (MMP), typically with a potentiometric dye that reports loss of the proton gradient across the inner mitochondrial membrane. The second measures cellular respiration directly, usually through oxygen consumption rate on a Seahorse extracellular flux analyzer, reporting basal respiration, maximal respiration after an uncoupler challenge, and respiration that persists under a specific inhibitor.

These two readouts are frequently discussed as though they measure the same underlying event. That assumption has a mechanistic basis: a protonophore or uncoupler that collapses the membrane potential will, in many cases, also impair oxidative phosphorylation and therefore respiration. But the relationship is not obligatory in both directions. Respiration can be impaired by mechanisms that act downstream of or independently from the membrane potential, including direct inhibition of individual electron transport chain complexes, substrate-level effects on the tricarboxylic acid cycle, or ATP synthase inhibition that can occur without a primary collapse of the proton gradient. Conversely, a chemical that produces a modest or transient membrane potential change may not manifest as a measurable change in oxygen consumption within the exposure window a given assay uses. Treating the two readouts as interchangeable risks building a composite toxicity score that quietly discards information from one phenotype or the other.

This question has direct practical consequences for how a quantitative structure-activity relationship (QSAR) model trained on one endpoint should be used. If a model trained only on MMP disruption is deployed as a general flag for "mitochondrial toxicity," its predictions should correlate with orthogonal respiration measurements in chemicals it was not trained to predict. We test this directly, using the subset of ToxCast and Tox21 chemicals that happen to have both MMP and Seahorse respirometry data available.

Our contribution is threefold. First, we show that a naive, blended concordance analysis between an MMP model and Seahorse hit calls is inflated by in-sample memorization once the chemicals are stratified by whether the model saw their primary endpoint label during training. Second, we report an honest, power-qualified discordance finding on the chemicals genuinely held out of training. Third, we argue, consistent with how our own companion MMP engine is scoped, that MMP disruption and respiratory impairment should be treated as distinct mitochondrial toxicity phenotype modules in a screening pipeline rather than combined into a single composite endpoint.

## 2. Methods

### 2.1 Primary MMP model

The primary classifier is a scaffold-split Random Forest trained as part of the MitoTox AI Phase I preliminary-data engine (locked repository tag `phase1-v1-locked`). Features are a 2,048-bit ECFP4 Morgan fingerprint concatenated with nine RDKit descriptors (molecular weight, calculated logP, topological polar surface area, hydrogen bond donor and acceptor counts, rotatable bond count, aromatic ring count, heavy atom count, and fraction of sp3 carbons). The model uses 500 trees with balanced class weighting and a fixed random seed of 42. Training data are 7,268 chemicals with a measured TOX21_MMP_ratio hit call (EPA ToxCast assay endpoint identifier aeid 1854), with activity defined as a continuous hit call of 0.9 or greater, the project-wide convention applied identically to every endpoint in this dataset. Chemicals were split by Bemis-Murcko scaffold rather than at random, so that no chemical scaffold appears in more than one of the training, validation, or test partitions (5,087, 1,090, and 1,091 chemicals respectively). On the held-out scaffold-split test set, the model achieves AUROC 0.796.

### 2.2 Seahorse respirometry subset

We identified 253 ToxCast chemicals with at least one of three Seahorse respirometry hit calls: basal respiration rate, maximal respiration rate, and inhibited respiration rate, drawn from the same cleaned modeling table used to build the primary MMP dataset. These respirometry assays are mechanistically orthogonal to the MMP assay: they measure oxygen consumption directly rather than membrane potential, and were run as a separate assay battery.

### 2.3 Leakage-aware stratification

Each of the 253 Seahorse chemicals was labeled according to its scaffold-split membership in the primary MMP model. We found that 153 of 253 chemicals (60.5 percent) fall inside the model's own training set. For these chemicals, the model saw the primary MMP endpoint label during training, though never the Seahorse label itself. A concordance analysis that blends these 153 chemicals together with the remaining 100 is not a genuine test of generalization for the 153, since the model has already had the opportunity to memorize chemical-specific patterns relevant to mitochondrial activity in general from their MMP label. We therefore report concordance in three strata: all 253 chemicals blended together, the 153 chemicals inside the scaffold-training set, and the 100 chemicals that are either in the validation or test fold or were never tested on the primary MMP endpoint at all. Only the third stratum constitutes a genuine orthogonal validation.

### 2.4 Concordance metric

For each Seahorse endpoint and each stratum, we computed the area under the receiver operating characteristic curve (AUROC) between the MMP model's predicted probability of activity and the corresponding Seahorse hit call, along with the raw agreement rate between the model's binary prediction at its default 0.5 probability threshold and the Seahorse hit call.

### 2.5 Power analysis

To characterize how much a discordance finding of this kind can and cannot resolve at n = 100, we computed the smallest true AUC detectable at 80 percent power using Hanley-McNeil analytic variance, cross-checked against a 20,000-run Monte Carlo simulation under a binormal model with a fixed seed of 42. We report this separately for the two balanced respiration endpoints (basal and maximal, approximately 64:36 class ratio in the held-out stratum) and the more imbalanced inhibited-respiration endpoint (approximately 14:86 class ratio).

## 3. Results

### 3.1 Concordance by stratum

Table 1 reports AUROC and agreement rate for all three endpoints across the three strata.

**Table 1.** MMP model concordance with Seahorse respirometry hit calls, stratified by scaffold-split membership.

| Membership | Endpoint | n | AUROC | Agreement at 0.5 |
|---|---|---|---|---|
| Blended (all 253) | Basal respiration | 253 | 0.628 | 0.553 |
| Blended (all 253) | Maximal respiration | 253 | 0.622 | 0.549 |
| Blended (all 253) | Inhibited respiration | 253 | 0.520 | 0.573 |
| In-sample training (n = 153) | Basal respiration | 153 | 0.672 | 0.654 |
| In-sample training (n = 153) | Maximal respiration | 153 | 0.669 | 0.621 |
| In-sample training (n = 153) | Inhibited respiration | 153 | 0.552 | 0.503 |
| Genuinely held out (n = 100) | Basal respiration | 100 | 0.470 | 0.400 |
| Genuinely held out (n = 100) | Maximal respiration | 100 | 0.558 | 0.440 |
| Genuinely held out (n = 100) | Inhibited respiration | 100 | 0.508 | 0.680 |

The pattern is consistent across both respiration endpoints with sufficient class balance to interpret an AUROC meaningfully. In-sample AUROC (0.669 to 0.672) looks like a real, if modest, signal. In the genuinely held-out stratum, that signal collapses to within a few points of chance (0.470 and 0.558). The inhibited-respiration endpoint shows weak class balance (only 14 active chemicals of 100 in the held-out stratum) and its agreement rate of 0.680 largely reflects the model's tendency to predict the majority class, not a meaningful discrimination signal, which the near-chance AUROC of 0.508 confirms directly.

### 3.2 Power to detect a true discordance effect

Table 2 reports the smallest true AUC detectable at 80 percent power, given the held-out sample size and class balance for each endpoint group.

**Table 2.** Minimum detectable AUC at 80 percent power, held-out Seahorse stratum.

| Endpoint group | n (active/inactive) | Minimum detectable AUC | Analytic power | Simulated power |
|---|---|---|---|---|
| Balanced respiration (basal, maximal) | 64/36 | 0.635 | 0.800 | 0.797 |
| Imbalanced inhibited respiration | 14/86 | 0.691 | 0.800 | 0.826 |

At this sample size, a true discordance effect smaller than AUC 0.635 on the balanced endpoints, or 0.691 on the imbalanced endpoint, cannot be reliably distinguished from chance. Both observed held-out AUROC values for the balanced endpoints (0.470 and 0.558) fall below this detection threshold, which means this analysis cannot distinguish a genuinely small or absent discordance effect from an underpowered test of a real but modest one.

## 4. Discussion

Read at face value, the held-out result shows no strong evidence that this MMP model predicts Seahorse-measured respiratory impairment in chemicals it was not trained on. The concordance that appeared present in the in-sample stratum was an artifact of the model having already seen those chemicals' primary endpoint labels during training, not evidence of a genuine cross-phenotype relationship.

Two explanations are equally consistent with the data we have, and this analysis cannot distinguish between them on its own. The first is that membrane potential disruption and respiratory impairment are, at the exposure levels and time points these assays use, mechanistically distinct enough that they do not reliably co-occur across a broad chemical space. The second is that 100 held-out paired chemicals is simply too small a sample to detect a real but modest discordance, since the power analysis shows that detecting an effect as large as AUC 0.60 to 0.65 requires roughly 121 to 554 paired compounds depending on the endpoint's class balance.

Either reading supports the same practical conclusion for screening design. A single composite mitochondrial toxicity score built from an MMP-only model should not be marketed or deployed as though it also captures respiratory impairment, because the available evidence does not support that it does. The honest path is to screen and validate each phenotype on its own terms, and to say plainly where the evidence for cross-phenotype inference is thin.

We state this limitation plainly rather than let it sit implicitly in the numbers. This is a retrospective, hypothesis-generating analysis performed on an opportunistic sample: chemicals that happened to have both MMP and Seahorse data collected, not a sample designed and powered in advance to detect discordance. It is not a substitute for a prospective, adequately powered discordance study. A prospective panel with Seahorse pairing prioritized, already designed at n = 150 compounds as part of the companion STTR Aim 2 plan, is the confirmatory test this finding calls for, and we present the present analysis as the motivation for running it rather than as a closed result.

### 4.1 Limitations

The chemical sample available for this analysis was not selected to be representative of either assay's full chemical space; it reflects whichever chemicals happened to be tested in both assay batteries historically. The held-out sample size (n = 100) is below the threshold needed to detect a modest true discordance effect at conventional power, as detailed in Table 2. We examined only three Seahorse-derived endpoints and did not attempt to model respiration directly as a QSAR target in this analysis; that comparison, model-versus-model rather than model-versus-assay, is left for future work.

## 5. Figures and tables

![Figure 1. MMP model concordance with Seahorse respirometry, by scaffold-split membership. AUROC drops to near chance in the genuinely held-out stratum.](figures/paper1_fig1_concordance.png)

**Figure 1.** Grouped bar chart of AUROC by membership stratum and endpoint (Table 1), with a chance-level reference line at 0.5, making the gap between in-sample and held-out concordance visually clear.

![Figure 2. Power to detect a true MMP-respiration discordance effect, as a function of paired sample size.](figures/paper1_fig2_power_curve.png)

**Figure 2.** Minimum detectable true AUC at 80 percent power as a function of sample size, plotted separately for the balanced and imbalanced endpoint class ratios, marking n = 100 (this analysis) and n = 150 (the planned prospective confirmatory panel).

Table 1 and Table 2 as presented above are formatted to the target journal's table style at the formatting stage.

## 6. Data and code availability

All data, model artifacts, and analysis scripts are available in the public repository `SID-6921/MitoTox-AI` at GitHub, under the tag `phase1-v1-locked`. The concordance analysis is implemented in `scripts/13_seahorse_concordance.py`; the power analysis is implemented in `scripts/17_seahorse_power_analysis.py` and documented in `docs/aim2_power_analysis.md`, section 4b. Underlying chemical screening data are drawn from EPA ToxCast and Tox21 invitrodb, a public resource (see `docs/source_data_manifest.md` in the same repository for exact file provenance).

## Data Availability Statement

All data and code supporting this study are publicly available at `https://github.com/SID-6921/MitoTox-AI`, tag `phase1-v1-locked`, as described in Section 6 above.

## Ethics Declaration

This study used only publicly available, de-identified, in vitro chemical screening data from EPA ToxCast and Tox21. No human or animal subjects were involved, and no new laboratory experiments were performed for this analysis.

## Author Contributions

Siddhardha Nanda conducted the computational analysis, drafted the manuscript, and verified all reported results against the underlying data. Narasaiah Kolliputi supervised the project, defined the scientific framing and endpoint selection, and reviewed the manuscript.

## Conflict of Interest Statement

The authors declare no competing financial interests.

## Funding Acknowledgment

This work was supported by Nexara Solutions LLC as preliminary data development for an NIH Small Business Technology Transfer (STTR) Phase I application.

## References

Kolliputi, N., & Nanda, S. (2026). MitoTox AI preliminary data engine, phase1-v1-locked [Software]. GitHub. https://github.com/SID-6921/MitoTox-AI

U.S. Environmental Protection Agency. (2025). ToxCast and Tox21 high-throughput screening data, invitrodb release v4.3. https://doi.org/10.23645/epacomptox.6062623

*Note: a full literature review for this paper's introduction and discussion has not yet been performed. The two citations above are placeholders for this draft's data-source citations only. Before submission, a proper literature search is needed to situate this finding against existing work on mitochondrial toxicity assay concordance, Seahorse-ToxCast comparisons, and composite versus single-phenotype screening score design. Flagging this rather than inventing citations to fill the gap.*
