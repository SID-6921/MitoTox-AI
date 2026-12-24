# Paper 1 outline: MMP-vs-respiration discordance

**Working title:** Mitochondrial membrane potential disruption does not predict impaired cellular respiration in held-out chemicals: a retrospective discordance analysis

**Candidate venues:** Toxicological Sciences, Chemical Research in Toxicology, or Computational Toxicology (journal). All three publish ToxCast/Tox21-based QSAR and mechanistic-concordance work.

## Abstract (draft, numbers verified against the repo)

Mitochondrial membrane potential (MMP) loss and impaired cellular respiration are both used as mitochondrial toxicity screening endpoints, often treated as interchangeable proxies for the same underlying liability. We trained a scaffold-split Random Forest classifier on TOX21_MMP_ratio (n=7,268 ToxCast/Tox21 chemicals, test AUROC 0.796) and applied it to the subset of chemicals with independent Seahorse respirometry data (n=253). Within chemicals the model had seen during training, apparent concordance with respiration hit calls looked reasonable (AUROC 0.55-0.67 across basal, maximal, and inhibited-respiration endpoints). Restricted to the 100 chemicals genuinely held out of training, concordance drops to near chance (AUROC 0.47-0.56). The in-sample numbers were inflated by memorization, not genuine cross-phenotype signal. We report this honestly as a retrospective, hypothesis-generating finding: a formal power analysis shows n=100 is underpowered to rule out a true discordance effect as large as AUC 0.60-0.65, so this result argues for prospective confirmation rather than standing on its own. We argue MMP and respiration should be modeled and validated as distinct mitochondrial toxicity phenotypes, not folded into one composite score.

## 1. Introduction

- Mitochondrial toxicity screening in New Approach Methodologies (NAM) contexts often treats MMP and respiration as interchangeable readouts of "mitochondrial dysfunction."
- Mechanistically they are not the same event: MMP loss (protonophore/uncoupler mechanism, membrane depolarization) is one proximate cause of impaired respiration, but respiration can also be impaired by direct electron transport chain inhibition, substrate-level effects, or ATP synthase inhibition without primary membrane depolarization, and conversely modest MMP loss does not always manifest as measurable respirometry change at a given exposure window.
- If a model trained on MMP alone is used as a general "mitochondrial toxicity" liability flag (a composite framing we explicitly reject, see MODEL_CARD.md in the companion repo), its predictions should correlate with orthogonal respiration measurements. We test whether they do, using the existing ToxCast/Tox21 chemicals that happen to have both assay types run.
- Contribution: (1) a leakage-aware concordance analysis showing the naive/blended number is inflated by in-sample memorization; (2) an honest, power-qualified discordance finding on the genuinely held-out subset; (3) a design argument for treating these as separate phenotype modules in screening pipelines, consistent with how our own Phase I engine is scoped (single-phenotype, not composite).

## 2. Methods

- **Primary model:** scaffold-split Random Forest from the locked MitoTox AI Phase I engine (`phase1-v1-locked` tag), ECFP4 2048-bit + 9 RDKit descriptors, 500 trees, Bemis-Murcko scaffold split (train 5,087 / val 1,090 / test 1,091).
- **Seahorse subset:** 253 ToxCast chemicals with any of three respirometry endpoints (basal respiration rate, maximal respiration rate, inhibited-respiration rate), identified from `mito_modeling_table.csv`.
- **Leakage-aware stratification:** every Seahorse chemical is labeled by its scaffold-split membership. 153/253 (60.5%) fall inside the MMP model's own training set, meaning the model saw their primary-endpoint label (not their Seahorse label) during training. A blended concordance number over all 253 is not a genuine validation for those 153. We report blended, in-sample (train-only), and held-out (val+test+untested-on-primary) concordance separately.
- **Concordance metric:** AUROC of the MMP model's predicted probability against each Seahorse hit call, plus raw agreement rate at the model's 0.5 decision threshold, computed per endpoint per stratum.
- **Power analysis:** Hanley-McNeil analytic variance plus a 20,000-run Monte Carlo simulation (binormal model, seed 42) for the smallest detectable true AUC at 80% power, given the held-out n and each endpoint's class balance.

## 3. Results

| Membership | Endpoint | n | AUROC | Agreement @0.5 |
|---|---|---|---|---|
| Blended (all 253) | basal respiration | 253 | 0.628 | 0.553 |
| Blended (all 253) | max respiration | 253 | 0.622 | 0.549 |
| Blended (all 253) | inhibited respiration | 253 | 0.520 | 0.573 |
| In-sample train (n=153) | basal respiration | 153 | 0.672 | 0.654 |
| In-sample train (n=153) | max respiration | 153 | 0.669 | 0.621 |
| In-sample train (n=153) | inhibited respiration | 153 | 0.552 | 0.503 |
| **Held-out (n=100)** | **basal respiration** | **100** | **0.470** | **0.400** |
| **Held-out (n=100)** | **max respiration** | **100** | **0.558** | **0.440** |
| **Held-out (n=100)** | **inhibited respiration** | **100** | **0.508** | **0.680** |

Figure 1: grouped bar chart of AUROC by membership stratum x endpoint, with a chance-level (0.5) reference line, to make the in-sample-vs-held-out gap visually obvious.

Figure 2 (power): smallest detectable true AUC at 80% power vs. n, for the balanced (basal/max, 64:36 class ratio) and imbalanced (inhibited, 14:86 ratio) endpoint classes, marking n=100 (this analysis) and n=150 (the planned Aim 2 confirmatory panel).

## 4. Discussion

- Read plainly: this MMP model shows no strong evidence of predicting Seahorse-measured respiratory impairment in chemicals it was not trained on. The in-sample numbers that looked like concordance were an artifact of the model having already seen those chemicals' primary-endpoint labels.
- Two explanations are equally consistent with the held-out data and this analysis cannot distinguish them: (a) MMP disruption and respiratory impairment are genuinely distinct toxicological events that do not reliably co-occur at the exposure levels tested, or (b) n=100 held-out paired chemicals is simply too small to detect a real but modest true effect (power analysis: detecting AUC 0.60-0.65 needs 121-554 paired compounds depending on endpoint balance).
- Either reading supports the same practical design decision: do not build or market a single composite "mitochondrial toxicity" score from an MMP-only model. Screen and validate each phenotype on its own terms.
- Limitation stated plainly, not buried: this is a retrospective, hypothesis-generating analysis on an opportunistic sample (chemicals that happened to have both assay types run), not a designed, adequately powered discordance study. A prospective panel with Seahorse pairing prioritized (n=150, already designed for the companion STTR Aim 2) is the confirmatory test this finding calls for.

## 5. Figures/tables to produce

1. Grouped bar chart (3 strata x 3 endpoints), AUROC, chance-level reference line.
2. Power curve (smallest detectable AUC vs. n), two class-balance regimes.
3. Table: full concordance table above, publication-formatted.

## 6. Data/code availability

Repo `SID-6921/MitoTox-AI`, tag `phase1-v1-locked`. Concordance script: `scripts/13_seahorse_concordance.py`. Power analysis: `scripts/17_seahorse_power_analysis.py`, `docs/aim2_power_analysis.md` section 4b.

## Open before drafting full text

- Confirm target venue and its citation style before writing citations.
- Decide whether to include the planned n=150 Aim 2 panel design as "future work" in this paper, or hold it fully for a separate Aim 2 results paper once that panel is actually run (recommend: mention briefly as planned confirmatory work, do not present as already-collected data).
