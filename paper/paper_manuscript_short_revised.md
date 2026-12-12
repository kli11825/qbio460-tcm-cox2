# Predicting COX-2 Inhibition by Traditional Chinese Medicine Constituents

Kevin Li, Andy Wu, and Mahtab Chowdhury

QBIO 460 Final Project Report

## Abstract

We asked whether models trained on published cyclooxygenase-2 (COX-2) assays could predict the inhibitory potency of constituents associated with traditional Chinese medicine (TCM). On a fixed test set separated from training by publication and molecular scaffold, none of 111 representation–model combinations beat the weighted COX-2 training-mean baseline, and the ten configurations that equalled it did so by regularizing away every coefficient and predicting the training mean. For COX-1, five of the 111 configurations scored below the baseline only when ranked on the test set; the bootstrap covers only the best of them, which was selected on that same test set, and with just four connected groups that result is inconclusive. Paired bootstrap intervals placed the three COX-2 model-minus-baseline gaps above zero when resampling test rows; resampling the connected publication–scaffold groups instead, the two forests remained above zero and the validation-selected model straddled it. Across five additional split seeds, the validation-selected models improved COX-2 error by at most 0.0074 pIC50 and had nonpositive test R². Under random splits within publications, models ranked compounds better than scrambled-label controls. The scaffold holdout comparison across three eligible publications was inconclusive. A separate docking analysis found no association between docking score and measured potency across 298 compounds. Published recombinant human COX-2 assays support micromolar inhibition by demethyleneberberine and palmatine. The available human oral pharmacokinetic examples concern mostly other constituents, whose peak plasma concentrations were below nominal in-vitro IC50 values. These results support specific in-vitro activities and show limited transfer of the tested models to unfamiliar chemistry.

## Introduction

Cyclooxygenases convert arachidonic acid to the precursor of prostaglandins and other prostanoids. Inflammatory signaling can induce COX-2, and the prostaglandins produced downstream contribute to inflammatory pain. COX-1 supports functions including gastric mucosal protection and platelet thromboxane synthesis. This distinction makes isoform selectivity biologically relevant [6,15,20]. We used celecoxib as a reference for enzyme potency and COX-1 as a secondary modeling endpoint. Establishing selectivity for a constituent would require comparable activity measurements against both human isoforms.

Medicinal plants are a source of candidate cyclooxygenase inhibitors [6]. Affinity screens can identify molecules for follow-up [3,5]. A purified-enzyme assay then tests inhibition of catalytic activity, while a cellular change in COX-2 expression addresses a different mechanism [8]. Connecting either observation to an oral preparation requires establishing that the preparation contains the constituent and that the relevant analyte reaches the site of action at a sufficient concentration.

The TCM scope of this project started from five herbs chosen for data availability rather than for a classical-formula rationale: *Scutellaria baicalensis*, *Coptis chinensis*, *Glycyrrhiza uralensis*, *Paeonia lactiflora*, and *Salvia miltiorrhiza*. Each had published constituents with measured human COX activity and, for at least some constituents, human oral pharmacokinetic reports that could be compared with the same analytes' assay potencies. Six reference drugs (ibuprofen, naproxen, diclofenac, indomethacin, celecoxib, and meloxicam) anchored the potency and exposure comparisons. Zhu et al. [21] benchmarked COX-2 inhibitor classification for TCM screening using random and scaffold splits. We evaluated prediction of measured human COX-2 potency with both publications and molecular scaffolds held out. We also compared purified constituents with celecoxib within individual enzyme assays and assessed whether reported oral plasma concentrations approached the corresponding assay potencies.

## Methods

### Dataset and prediction task

We curated saved ChEMBL records for human COX-1 and COX-2 [1]. The original workflow standardized 4,934 structures and retained 1,660 within-assay compound labels (assay rows) after checks of target, assay context, and source. IC50 is the concentration producing 50% inhibition under the assay conditions. We modeled exact values as pIC50 = 6 − log10(IC50 in µM), with larger values indicating greater potency. Censored values and other endpoints were excluded from model labels. We retained separate assay records and weighted each row by the inverse of its compound’s row count so heavily reported compounds would not dominate the error metric.

We linked records that shared a publication or a Murcko scaffold, the molecular core defined by rings and their linkers. We assigned whole connected groups before scoring the models so related structures and records from the same publication stayed together. This makes the test closer to screening a new series with unpublished activity. The initial set of 14 candidates and six reference drugs was excluded by chemical identity, removing 81 of the 1,660 label rows and leaving 1,579 rows for modeling (1,400 COX-2 and 179 COX-1). Compound counts below are unique standardized structures (InChIKeys); row counts differ when a structure appears in more than one assay. The primary split (seed 460) contained 812 training, 280 validation, and 268 test compounds for COX-2 (840 / 280 / 280 rows), and 107, 36, and 36 for COX-1 (one row per compound).

To compare learned and hand-designed representations with the same learner, we trained 200-tree random forests on radius-2, 2,048-bit Morgan fingerprints and frozen MoLFormer embeddings [2]. The fingerprints encode local neighborhoods, while the pretrained model learns features from molecular strings. We chose tree depth by validation error. The broader sweep crossed 12 representations with 12 learner settings, testing 111 of 144 possible combinations per target. The grid ranged from regularized linear models to tree ensembles and nonlinear regressors. Using the same partitions, sample weights, and baseline across models lets differences in test error reflect the representation and learner under evaluation.

We selected hyperparameters and models using weighted root-mean-square error (RMSE) on validation data, then evaluated the selected configuration on held-out test data. The baseline predicts the compound-weighted mean training pIC50 for every test record. We shuffled training labels five times to check whether the selected configuration gained accuracy from the actual labels. We also repeated a 23-configuration subset on five new allocations of the same connected groups to check sensitivity to the primary split. To attach uncertainty to the holdout comparison, we computed paired bootstrap 95% percentile intervals (5,000 resamples) on the weighted test-RMSE gap (model minus baseline), scoring model and baseline on the same resample under the same inverse-count weights. We resampled in two ways: individual test rows (row-level; 280 COX-2 and 36 COX-1 rows) and whole connected publication–scaffold groups (group-level; 21 COX-2 and 4 COX-1 groups), the unit from which the split was built. Four of the six comparisons reused saved held-out predictions from the earlier sensitivity run, which fitted 200-tree Morgan and MoLFormer forests with validation-chosen depth; the remaining two, the COX-2 validation-selected Avalon fingerprint model with extremely randomized trees and the COX-1 MACCS configuration selected on test error, had no stored per-row predictions and were refitted with the sweep hyperparameters (300 trees, maximum depth 8, at least two samples per leaf, half the features considered per split, random seed 460), reproducing the reported test errors of 1.0229 and 1.1629 before resampling.

### Transfer diagnostics and docking

On the development data, we compared five-fold cross-validation under molecule-only and joint publication–scaffold separation. The gap measures how evaluation changes when close analogues and shared publication context can enter different folds. To investigate disagreement between publications, we estimated within-compound variation for repeated COX-2 compounds. We also subtracted each publication’s mean pIC50 from its labels to test whether removing mean shifts improved within-publication ranking on the strict holdout.

A separate analysis held publication fixed. Ten series qualified with at least 20 compounds, pIC50 SD ≥ 0.3, and a pIC50 range ≥ 1.0; that activity-range filter was applied only to this within-publication ranking arm, not to the joint publication–scaffold holdout used for the main sweep. We crossed Morgan fingerprints and standardized RDKit descriptors with ridge regression, random forests, and radial-basis support vector regression. Five-fold cross-validation pooled out-of-fold predictions, with hyperparameter selection in inner three-fold cross-validation. We used six seeds and matched label scrambles. Three series had enough scaffolds for both random compound and whole-core splits. Pairing the comparison within each of these series holds the published assay, compounds, and model grid fixed. Each publication contributed one paired contrast because runs within the same publication reuse the same measurements.

We also docked 300 curated compounds to the celecoxib pocket of a rigid murine COX-2 structure (PDB 3LN1) using AutoDock Vina and gnina [18–20]. Redocking celecoxib checked recovery of its known pose. We compared docking scores with measured pIC50 by Spearman correlation, excluding two nonphysical scores. These were the only two of the 300 curated compounds with a positive Vina score (+9.525 and +2.027 kcal/mol); the docking findings record them as out-of-box placements, meaning the optimizer could not place the ligand inside the 22 Å docking box, rather than predictions of no binding.

### Assay and exposure review

We traced selected potency measurements to primary sources, checking compound identity, plant material, assay endpoint, and enzyme species and origin. We compared constituent and celecoxib IC50 values within each assay and preserved inequalities. For oral exposure, we converted published total plasma Cmax to micromolar units and divided by the nominal enzyme IC50 for the same analyte. Each ratio is conditional on the studied preparation and dose. We kept animal data separate.

## Results

### Joint publication and scaffold holdout limits prediction

On the primary COX-2 split, weighted test RMSE was 0.9705 pIC50 for the weighted training mean. A one-unit pIC50 error corresponds to a tenfold concentration difference. Inside the 111-configuration sweep, the Morgan and MoLFormer random forests reached 1.0122 and 1.0119, and the validation-selected model, using Avalon fingerprints and extremely randomized trees, reached 1.0229. No configuration of the 111 had a test error below the baseline. Ten matched it to full floating-point precision (0.9705478542403314 for the baseline and for each of them), every one a Lasso or ElasticNet fit that also reproduced the baseline’s test R² of −0.0296 and left rank correlation undefined, the signature of an L1 penalty shrinking all coefficients to zero so the model returns the training mean for every compound. The best of 111 therefore matched the baseline only by degenerating into it, and none beat it. 

The COX-1 weighted training-mean baseline was 1.2134, and the validation-selected COX-1 model also had higher error than that baseline (Figure 1). COX-1 serves as a secondary check because the 36 test compounds fall into only four connected groups spanning five publications. Five of the 111 COX-1 configurations fell below the COX-1 baseline when ranked on test error, the lowest being MACCS fingerprints with extremely randomized trees at 1.1629; selecting on the test set is not a holdout estimate, and that configuration would require independent confirmation.

The six bootstrap comparisons in Table 1 are paired. Four of them use forests from the separate sensitivity run rather than the sweep grid: the COX-2 Morgan and MoLFormer forests score 1.0403 and 1.0087 there (1.0122 and 1.0119 in the sweep), and the COX-1 Morgan forest scores 1.4776 there (1.4831 in the sweep) while the COX-1 MoLFormer forest scores 1.3183 in both. Row-level intervals for the three COX-2 models lie entirely above zero ([+0.018, +0.086] for the validation-selected model, [+0.046, +0.093] for the Morgan forest, [+0.014, +0.062] for the MoLFormer forest), as do those for the two COX-1 forests ([+0.183, +0.346] and [+0.009, +0.208]). The only point estimate that favors a model is the COX-1 configuration selected on test error (the best of the five COX-1 configurations below baseline; the other four were not bootstrapped), 1.1629 against the 1.2134 baseline: its gap of −0.050 has a row-level interval of [−0.273, +0.148], and the model had lower RMSE than the baseline in 68% of row-level bootstrap draws, so even that test-selected ceiling is not distinguishable from the baseline.

Row-level resampling treats the test rows as independent, but the split allocates whole connected groups, so the row-level intervals are anti-conservative and the group-level intervals are the more conservative reading. At group level the COX-2 validation-selected model straddles zero ([−0.005, +0.116]) and the Morgan and MoLFormer forests only just exclude it ([+0.003, +0.131] and [+0.001, +0.066]). The four-group COX-1 intervals are wide: the Morgan forest still excludes zero ([+0.196, +0.367]), while the MoLFormer forest ([−0.064, +0.396]) and the test-selected ceiling ([−0.424, +0.459]; 57.8% of group-level draws favored the model) straddle it. The data therefore do not support any of these models beating the training mean, and the conservative reading is that they are no better than the baseline rather than reliably worse.

For scale, the pooled within-compound cross-publication SD on COX-2 was 0.713 pIC50 (18 repeated compounds; indicative context, not a hard floor) against the 0.9705 baseline. The measured gaps are small beside it, and none of the intervals supports beating the mean. Resting on only 18 compounds, it indicates the scale of cross-publication disagreement, not the best error any model could reach, so we draw no conclusion about headroom.

Table 1. Group-level paired bootstrap 95% intervals on weighted test-RMSE gaps (model − baseline; baselines 0.9705 for COX-2 and 1.2134 for COX-1), resampling connected publication–scaffold groups (21 COX-2, 4 COX-1); setup in Methods. The percentage is the share of bootstrap draws in which the model had lower RMSE than the baseline, a descriptive summary and not a hypothesis-test p-value. “Saved” and “refit” rows are explained in Methods. Full row-level intervals and draw percentages are in the supplement, results/2026-12-11-bootstrap-ci; group-level source: results/2026-12-11-bootstrap-ci-group.

| Target | Model | Model wRMSE | Gap | Group-level 95% CI | % of draws favoring the model | Predictions |
| --- | --- | ---: | ---: | --- | ---: | --- |
| COX-2 | Validation-selected (Avalon / ExtraTrees) | 1.0229 | +0.052 | [−0.005, +0.116] | 3.5% | refit |
| COX-2 | Morgan forest | 1.0403 | +0.070 | [+0.003, +0.131] | 2.1% | saved |
| COX-2 | MoLFormer forest | 1.0087 | +0.038 | [+0.001, +0.066] | 2.4% | saved |
| COX-1 | Morgan forest | 1.4776 | +0.264 | [+0.196, +0.367] | 0.0% | saved |
| COX-1 | MoLFormer forest | 1.3183 | +0.105 | [−0.064, +0.396] | 14.7% | saved |
| COX-1 | Test-selected (MACCS / ExtraTrees) | 1.1629 | −0.050 | [−0.424, +0.459] | 57.8% | refit |


![On both held-out tests, models selected on validation have higher prediction error than the training mean](../figures/sweep_validation_selected_short_revised.png)

Figure 1. Weighted RMSE for the training mean and the validation-selected model on the fixed publication- and scaffold-separated tests. Lower values indicate better predictions. The COX-1 and COX-2 test sets contain 36 and 268 compounds, respectively. Source: saved model sweep results.

In the development-only check, both representations improved on baseline with molecule-only separation and lost that advantage with joint publication and scaffold separation (Figure 2). This confirms that the modeling pipeline could learn under easier validation conditions. On the stricter COX-2 test split, shuffling labels gave a mean RMSE of 0.9876 compared with 1.0229 for real labels. This control found no advantage from the real labels for the selected configuration and used only five shuffles. On five reseeded allocations of the same connected groups, the validation-selected COX-2 model edged out the mean on every seed, by 0.0007–0.0074 pIC50 (mean gap −0.0037, SD 0.0026), with test R² at or below zero in all five. This runs opposite to the primary split (seed 460), where the validation-selected model lost to the mean by +0.052 pIC50: across the six allocations the model-minus-baseline gap ranges from −0.0074 to +0.052, so its sign depends on the split and the primary split is the least favorable of the six. The selected COX-1 model lost to the mean on every seed. These five-seed differences are point estimates with no intervals; the bootstrap intervals above apply to the fixed primary split only.

![Cross-validation gains depend on the split used](../figures/diagnostic_gains.png)

Figure 2. Five-fold cross-validation gains on development data, computed as mean-baseline RMSE minus model RMSE. Positive values favor the models. The original fixed test data were excluded.

### Ranking within publications

The pooled within-compound SD across publications was 0.713 pIC50, against the fixed COX-2 baseline RMSE of 0.9705. This estimate comes from 18 compounds with measurements in more than one publication and is indicative context for the error scale, not a performance limit. COX-1 lacked enough repeats for an estimate. Centering COX-2 labels within 152 publications accounted for roughly 55% of pooled variance, yet the centered-target diagnostic gave mean within-publication test Spearman of +0.0350 over six strict splits versus −0.0289 for scrambled labels (p = 0.2973).

Figure 3 shows the two split designs for the models trained within publications.

![Within-publication ranking under random and scaffold-separated folds](../figures/scaffold_transfer_contrast.png)

Figure 3. Within-publication out-of-fold Spearman. Panel A compares real labels with scrambled controls under random splits (10 publications) and core-separated splits (3 publications). Panel B pairs both split designs in the three eligible publications. Each dot represents one publication.

When training and evaluation both took place within a publication, random compound splits yielded mean out-of-fold Spearman of +0.2995 versus −0.0694 for scrambled labels (10 publications, paired p = 0.0012). In the three publications eligible for both splits, mean Spearman was +0.2203 under random splitting and +0.0934 under whole-core holdout. The paired contrast was inconclusive (p = 0.084), as was the whole-core comparison with scrambled labels (p = 0.31). Only series with enough distinct scaffolds could support both splits. Under random splits, the two strongest series averaged Spearman correlations of 0.65–0.66, while potency prediction was uneven and only 58% of runs beat their study’s training-mean baseline on held-out RMSE.

### Docking scores show little association with potency

The top redocked celecoxib pose was 0.479 Å from the crystal pose. Across 298 compounds from 94 publications, Spearman correlations with measured pIC50 were −0.044 for negated Vina score, −0.040 for gnina affinity, and +0.070 for gnina’s convolutional affinity (p = 0.45, 0.49, and 0.23). Adding docking scores to Morgan fingerprints on the docked subset yielded RMSE of 0.964 against a subset baseline of 0.892. The redocking control supports pose recovery for celecoxib in its own pocket. The score comparisons give little support for predicting potency across the curated set (Figure 4). This docking null is subject to the same species and heterogeneity limits applied to the bioactivity evidence. The receptor is murine COX-2, whereas the measured potencies are human COX-2 values, so the comparison tests fit to a mouse pocket against human-enzyme inhibition; the similarity of the murine and human active sites was not checked in this project. The 298 compounds are pooled across 94 publications, so differences in assay conditions between publications can obscure a score–potency relationship, just as they limit the pooled machine-learning comparison. The absence of correlation therefore does not rule out an association within a single species and a single assay.

![Scatterplot of Vina docking scores and measured pIC50 for 298 compounds](../figures/docking_vs_pIC50.png)

Figure 4. Vina score versus measured pIC50. More negative raw scores indicate stronger predicted binding. The reported Spearman uses negated scores so higher values indicate stronger predicted binding.

### Matched assays support micromolar activity for specific constituents

Two studies from a shared research group used explicitly recombinant human COX-2 and included celecoxib as a same-assay activity control [3,4]. Demethyleneberberine had IC50 values of 16.79 µM in Huai [3] and 13.46 µM in Wang [4], and palmatine 23.47 µM in Huai and 38.31 µM in Wang. Dividing each value by the celecoxib control measured in the same study (0.087 µM in Huai [3] and 0.070 µM in Wang [4]) gives 193 and 192 for demethyleneberberine and 270 and 547 for palmatine, so the two constituents were about 192 to 547 times less potent than celecoxib under the same assay conditions. Berberine was censored above 100 µM in both studies. The primary preparations were Phellodendron or Zi-shen pill, and the occurrence links for demethyleneberberine and palmatine to the selected Coptis herb remained provisional. Agreement between the two studies provides an estimate of scale under related assay conditions. Independent-laboratory replication remains open.

Li and colleagues reported four constituents at 23.8–58.9 µM against 0.0287 µM for celecoxib, using human COX-2 of unspecified recombinant status [5]. In the supplement, one reported response column was effectively the mean of the other two in all 20 rows, leaving the number of independent replicates uncertain. Cao and colleagues reported cryptotanshinone at 22 µM against celecoxib at 0.050 µM in a human COX-2 assay [6]. David Yue-Wei Lee is an author on both Wang [4] and Cao [6], so three of the four potency panels are authorship-linked; the only panel without that overlap is Li [5], which is also the panel this report partly discounts and the one on which five of the seven exact exposure ratios depend (the other two, for cryptotanshinone, use Cao [6]). A correction notice was later published for Li [5] (Frontiers, 09 November 2026); it corrects an omitted equal-contribution credit for one author and lists no changes to the reported values. The wogonin comparison was excluded after tracing the cited value through Singh [7] to Chi [8], where the measurement came from mouse RAW264.7 cell homogenate rather than purified human enzyme; the peony flower panel with unresolved enzyme species was likewise outside the main comparisons [14] (Figure 5).

![Published constituent and celecoxib IC50 values shown separately for each assay](../figures/within_assay_potency.png)

Figure 5. Published COX-2 IC50 values by study [3–6]. Red points identify celecoxib. Open points with arrows mark lower bounds. Li used human enzyme with recombinant status unspecified. Timosaponin A-I was an assay companion outside the selected herbs.

### Reported oral exposures are below the corresponding nominal IC50 values

Exact human constituent Cmax/IC50 ratios in the selected studies ranged from 0.000557 to 0.0286, putting total plasma peaks roughly 35–1,795 times below nominal assay IC50 values [5,6,9–13]. For example, cryptotanshinone’s peak concentration was about 23 times higher after the Salvia granular powder than after decoction at the same crude-herb equivalent, yet both exposure ratios were below one [6,13]. Human berberine Cmax was 0.001290 µM after a single 1,000 mg dose [12], yielding a ratio below 0.0000129. Berberine was the only constituent shared between the qualifying recombinant potency panels and the human exposure examples. Every exact constituent ratio used enzyme potency from Li (five ratios) or Cao (two). The rat examples for demethyleneberberine and palmatine are shown separately (Figure 6).

![Ratios of total plasma peak concentration to assay IC50, separated by species](../figures/exposure_margins.png)

Figure 6. Total plasma Cmax divided by nominal enzyme IC50 for selected preparations. The dashed line marks a ratio of one and the arrow shows berberine’s upper bound. Human and rat observations are shown separately [9–13,15–17].

## Discussion

The models show evidence of ranking compounds inside published chemical series. The deployment question is whether that ranking transfers to a new series, where a screening tool would be most valuable. On the joint holdout, even broad model selection gave baseline-level performance. The centered-target experiment shows that subtracting publication means was insufficient. The comparison across three eligible publications leaves the contribution of scaffold transfer unresolved. Variation in assay conditions can remain after centering, and the exact-IC50 filter excludes censored inactives. The released curated table carries only exact ("=") relations for all 1,660 labels, so no censored records remain in it to count; censored measurements were dropped upstream within the 337 records excluded as not exact-molar IC50, and a count specific to censored inactives is not separately recoverable from the released artifacts. These constraints limit the result to the measurements and evaluation used here. Zhu et al. [21] compared random forest, deep learning and graph neural network classifiers for COX-2 inhibitors and found a random forest classifier most effective for screening TCM-derived compounds; our regression of potency with whole publication–scaffold groups held out asks a different question, so a baseline-level result here does not contradict the usefulness of a classifier under another evaluation.

The most interpretable biochemical evidence comes from constituent and drug measurements generated within the same enzyme assay. The review fell short of this project’s initial aim, which was to find three reference drugs and three constituents from two of the selected herbs measured together in one assay, and the eligible records were too sparse to serve as a model validation set. The COX-2 results establish activity under the reported assay conditions. For example, the accompanying COX-1 assay in Cao used ovine enzyme, so it cannot establish selectivity between the two human isoforms [6].

The exposure ratios compare total plasma peaks with nominal enzyme concentrations from different studies. Tissue concentrations, unbound fractions, metabolites, and local exposure remain unresolved. The comparison itself stands: measured total plasma peaks were roughly 35 to 1,795 times below the nominal assay IC50 values. How that gap would change after correcting for protein binding is not guaranteed, because binding can affect both the plasma concentration and the assay potency, and unbound plasma concentrations and assay-matched binding were not measured for these analytes. The human exposure data also leave a specific gap for the two strongest recombinant-enzyme examples, demethyleneberberine and palmatine. The ratios therefore inform the plausibility of systemic COX-2 engagement for the studied analytes and preparations. Clinical effects of whole preparations remain outside this evidence.

The next test would use several drug controls and authenticated purified constituents in a common human COX-2 assay, with independent replicates and full dose–response curves. Where systemic activity is the hypothesis, the same constituents should have dose- and formulation-matched unbound exposure measurements. A larger panel of independently tested series could support a prespecified scaffold-transfer evaluation.

## Conclusion

None of the 111 tested COX-2 configurations beat the training-mean baseline under joint publication and scaffold separation; five COX-1 configurations scored below the COX-1 baseline only when ranked on test error, and the bootstrap covers only the best of them, which was chosen on that same test set; with only four connected groups, that result is inconclusive. Resampling the connected publication–scaffold groups that define the split rather than individual rows, the COX-2 model-minus-baseline intervals do not support any model beating the baseline. The models ranked compounds under random splits within publications. Evidence for a drop under scaffold holdout was inconclusive. The literature supports micromolar inhibition by specific purified compounds. The available oral measurements leave systemic COX-2 engagement unestablished.

## Data and code availability

The repository contains curated ChEMBL tables, split assignments, analysis scripts, saved result files, and figures, including the group-level bootstrap behind Table 1 (`results/2026-12-11-bootstrap-ci-group/`), the row-level bootstrap supplement with full row-level intervals and draw percentages (`results/2026-12-11-bootstrap-ci/`), and the sweep folder `results/2026-12-03-ml-sweep` with `results.json`. The full-length report with complete diagnostics, assay provenance, and appendices is in the same `paper/` folder as this short edition.

Repository: https://github.com/kli11825/qbio460-tcm-cox2

## References

[1] Zdrazil B, et al. (2024). The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. Nucleic Acids Research, 52, D1180-D1192. https://doi.org/10.1093/nar/gkad1004

[2] Ross J, et al. (2022). Large-scale chemical language representations capture molecular structure and properties. Nature Machine Intelligence, 4, 1256-1264. https://doi.org/10.1038/s42256-022-00580-7

[3] Huai J, et al. (2019). Characterization and screening of cyclooxygenase-2 inhibitors from Zi-shen pill by affinity ultrafiltration-ultra performance liquid chromatography mass spectrometry. Journal of Ethnopharmacology, 241, 111900. https://doi.org/10.1016/j.jep.2019.111900

[4] Wang S, et al. (2021). The bioactive alkaloids identified from Cortex Phellodendri ameliorate benign prostatic hyperplasia via LOX-5/COX-2 pathways. Phytomedicine, 93, 153813. https://doi.org/10.1016/j.phymed.2021.153813

[5] Li L, et al. (2026). Integrated AUF-UPLC-MS and fraction-activity correlation to identify COX-2-targeted constituents of Shaoyao Gancao decoction. Frontiers in Chemistry, 14, 1912431. https://doi.org/10.3389/fchem.2026.1912431

[6] Cao H, et al. (2010). Discovery of cyclooxygenase inhibitors from medicinal plants used to treat inflammation. Pharmacological Research, 61, 519-524. https://doi.org/10.1016/j.phrs.2010.02.007

[7] Singh P, et al. (2015). Indole based peptidomimetics as anti-inflammatory and anti-hyperalgesic agents: Dual inhibition of 5-LOX and COX-2 enzymes. European Journal of Medicinal Chemistry, 97, 104-123. https://doi.org/10.1016/j.ejmech.2015.04.044

[8] Chi YS, et al. (2001). Effect of wogonin, a plant flavone from Scutellaria radix, on the suppression of cyclooxygenase-2 and the induction of inducible nitric oxide synthase in lipopolysaccharide-treated RAW 264.7 cells. Biochemical Pharmacology, 61, 1195–1203. https://doi.org/10.1016/S0006-2952(01)00597-4

[9] Hu DD, et al. (2017). Evaluation of the pharmacokinetics and renal excretion of Ma-Zi-Ren-Wan in health subjects. World Journal of Traditional Chinese Medicine, 3(2), 8–15. https://doi.org/10.15806/j.issn.2311-8571.2016.0050

[10] Suzuki T, et al. (2017). A highly sensitive LC–MS/MS method for simultaneous determination of glycyrrhizin and its active metabolite glycyrrhetinic acid: Application to a human pharmacokinetic study after oral administration. Biomedical Chromatography, 31, e4032. https://doi.org/10.1002/bmc.4032

[11] Gunnarsdóttir S, et al. (1997). Glycyrrhetic Acid in Human Blood after Ingestion of Glycyrrhizic Acid in Licorice. Pharmacology & Toxicology, 81, 300-302. https://doi.org/10.1111/j.1600-0773.1997.tb00010.x

[12] Blöcher JA, et al. (2025). Sex-Dependent Effects of CYP2D6 on the Pharmacokinetics of Berberine in Humans. Clinical Pharmacology & Therapeutics, 117(1), 250–260. https://doi.org/10.1002/cpt.3454

[13] Xing L, et al. (2017). Bioavailability and pharmacokinetic comparison of tanshinones between two formulations of Salvia miltiorrhiza in healthy volunteers. Scientific Reports, 7, 4709. https://doi.org/10.1038/s41598-017-02747-4

[14] Zhou H, Li T, Li B, Sun S. (2023). Skin health properties of Paeonia lactiflora flower extracts and tyrosinase inhibitors and free radical scavengers identified by HPLC post-column bioactivity assays. Heliyon, 9, e18569. https://doi.org/10.1016/j.heliyon.2023.e18569

[15] US Food and Drug Administration. (2024). CELEBREX prescribing information. Section 12.3 and Table 4. https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/020998s058lbl.pdf

[16] Li J, Zhang Q, Chen Y, Lu C, Tong Y. (2023). Pharmacokinetics, Tissue Distribution and Excretion of Demethyleneberberine, a Metabolite of Berberine, in Rats and Mice. Molecules, 28(23), 7725. https://doi.org/10.3390/molecules28237725

[17] Zheng JY, et al. (2017). Pharmacokinetics and oral bioavailability of palmatine and jatrorrhizine in Huangteng in rats. Zhongguo Zhong Yao Za Zhi, 42(14), 2773–2778. PMID 29098836. https://doi.org/10.19540/j.cnki.cjcmm.20170523.002

[18] Eberhardt J, et al. (2021). AutoDock Vina 1.2.0: New Docking Methods, Expanded Force Field, and Python Bindings. Journal of Chemical Information and Modeling, 61, 3891-3898. https://doi.org/10.1021/acs.jcim.1c00203

[19] McNutt AT, et al. (2021). GNINA 1.0: molecular docking with deep learning. Journal of Cheminformatics, 13, 43. https://doi.org/10.1186/s13321-021-00522-2

[20] Wang JL, et al. (2010). The novel benzopyran class of selective cyclooxygenase-2 inhibitors. Part 2: The second clinical candidate having a shorter and favorable human half-life. Bioorganic & Medicinal Chemistry Letters, 20, 7159-7163. https://doi.org/10.1016/j.bmcl.2010.07.054

[21] Zhu ZX, Liu B, Xiao YW, Chang J. (2026). Machine Learning-Aided Drug Repurposing for Screening COX-2 Inhibitors from Traditional Chinese Medicines. Pharmaceuticals, 19(6), 878. https://doi.org/10.3390/ph19060878
