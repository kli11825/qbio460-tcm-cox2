# Predicting COX-2 Inhibition by Traditional Chinese Medicine Constituents

Kevin Li, Andy Wu, and Mahtab Chowdhury

QBIO 460 Final Project Report

## Abstract

We asked whether models trained on published cyclooxygenase-2 (COX-2) assays could predict the inhibitory potency of constituents associated with traditional Chinese medicine (TCM). On a fixed test set separated from training by publication and molecular scaffold, none of 111 representation–model combinations beat the weighted training-mean baseline. Across five additional split seeds, the validation-selected models improved COX-2 error by at most 0.0074 pIC50 and had nonpositive test R². Inside individual publications, models ranked compounds better than scrambled-label controls under random compound splits. Ranking weakened when whole scaffolds were held out, although only three publications supported the paired comparison. A separate docking analysis found no association between docking score and measured potency across 298 compounds. Published recombinant human COX-2 assays support micromolar inhibition by demethyleneberberine and palmatine. The available human oral pharmacokinetic examples concern mostly other constituents, whose peak plasma concentrations were below nominal in-vitro IC50 values. These results support specific in-vitro activities and show limited transfer of the tested models to unfamiliar chemistry.

## Introduction

Cyclooxygenases convert arachidonic acid to the precursor of prostaglandins and other prostanoids. Inflammatory signaling can induce COX-2, and the prostaglandins produced downstream contribute to inflammatory pain. COX-1 supports functions including gastric mucosal protection and platelet thromboxane synthesis. This distinction makes isoform selectivity biologically relevant [6,15,20]. We used celecoxib as a reference for enzyme potency and COX-1 as a secondary modeling endpoint. Establishing selectivity for a constituent would require comparable activity measurements against both human isoforms.

Medicinal plants are a source of candidate cyclooxygenase inhibitors [6]. Affinity screens can identify molecules for follow-up [3,5]. A purified-enzyme assay then tests inhibition of catalytic activity, while a cellular change in COX-2 expression addresses a different mechanism [8]. Connecting either observation to an oral preparation requires establishing that the preparation contains the constituent and that the relevant analyte reaches the site of action at a sufficient concentration.

Our primary question was whether molecular structure could predict measured human COX-2 inhibitory potency for compounds from unseen chemical series and publications. We tested whether structure-based predictions improved on the weighted training mean when both sources of overlap were withheld. Separately, we asked how purified constituents compared with celecoxib within the same enzyme assay and whether reported oral plasma concentrations approached the assay potencies. These questions distinguish predicting a laboratory endpoint from assessing the plausibility of systemic inhibition.

## Methods

### Dataset and prediction task

We curated saved ChEMBL records for human COX-1 and COX-2 [1]. The original workflow standardized 4,934 structures and retained 1,660 within-assay compound labels after checks of target, assay context, and source. IC50 is the concentration producing 50% inhibition under the assay conditions. We modeled exact values as pIC50 = 6 − log10(IC50 in µM), with larger values indicating greater potency. Censored values and other endpoints were excluded from model labels. We retained separate assay records and weighted each row by the inverse of its compound’s row count so heavily reported compounds would not dominate the error metric.

We linked records that shared a publication or a Murcko scaffold, the molecular core defined by rings and their linkers. We assigned whole connected groups before scoring the models so related structures and records from the same publication stayed together. This makes the test closer to screening a new series with unpublished activity. The initial set of 14 candidates and six reference drugs was excluded by chemical identity. The primary split (seed 460) contained 812 training, 280 validation, and 268 test compounds for COX-2, and 107, 36, and 36 for COX-1.

To compare learned and hand-designed representations with the same learner, we trained 200-tree random forests on radius-2, 2,048-bit Morgan fingerprints and frozen MoLFormer embeddings [2]. The fingerprints encode local neighborhoods, while the pretrained model learns features from molecular strings. We chose tree depth by validation error. The broader sweep crossed 12 representations with 12 learner settings, testing 111 of 144 possible combinations per target. The grid ranged from regularized linear models to tree ensembles and nonlinear regressors. Using the same partitions, sample weights, and baseline across models lets differences in test error reflect the representation and learner under evaluation.

We selected hyperparameters and models using weighted root-mean-square error (RMSE) on validation data, then evaluated the selected configuration on held-out test data. The weighted training mean sets the error level for a prediction that uses no molecular features. We shuffled training labels five times to check whether the selected configuration gained accuracy from the actual labels. We also repeated a 23-configuration subset on five new allocations of the same connected groups to check sensitivity to the primary split.

### Transfer diagnostics and docking

On the development data, we compared five-fold cross-validation under molecule-only and joint publication–scaffold separation. The gap measures how evaluation changes when close analogues and shared publication context can enter different folds. To investigate disagreement between publications, we estimated within-compound variation for repeated COX-2 compounds. We also subtracted each publication’s mean pIC50 from its labels to test whether removing mean shifts improved within-publication ranking on the strict holdout.

A separate analysis held publication fixed. Ten series qualified with at least 20 compounds, pIC50 SD ≥ 0.3, and a pIC50 range ≥ 1.0. We crossed Morgan fingerprints and standardized RDKit descriptors with ridge regression, random forests, and radial-basis support vector regression. Five-fold cross-validation pooled out-of-fold predictions, with hyperparameter selection in inner three-fold cross-validation. We used six seeds and matched label scrambles. Three series had enough scaffolds for both random compound and whole-core splits. Pairing the comparison within each of these series holds the published assay, compounds, and model grid fixed. Each publication contributed one paired contrast because runs within the same publication reuse the same measurements.

We also docked 300 curated compounds to the celecoxib pocket of a rigid murine COX-2 structure (PDB 3LN1) using AutoDock Vina and gnina [18–20]. Redocking celecoxib checked recovery of its known pose. We compared docking scores with measured pIC50 by Spearman correlation, excluding two nonphysical scores.

### Assay and exposure review

We traced selected potency measurements to primary sources, checking compound identity, plant material, assay endpoint, and enzyme species and origin. We compared constituent and celecoxib IC50 values within each assay and preserved inequalities. For oral exposure, we converted published total plasma Cmax to micromolar units and divided by the nominal enzyme IC50 for the same analyte. Each ratio is conditional on the studied preparation and dose. We kept animal data separate.

## Results

### Joint publication and scaffold holdout limits prediction

On the fixed COX-2 test set, weighted RMSE was 0.971 pIC50 for the training mean, 1.040 for the Morgan forest, and 1.009 for the MoLFormer forest. A difference of one pIC50 unit corresponds to a tenfold concentration difference, so these errors are substantial for comparing potencies. The validation-selected model from the broader sweep, using Avalon fingerprints and extremely randomized trees, reached 1.0229 versus 0.9705 for the baseline. The validation-selected COX-1 model, radial-basis support vector regression, also lost to the mean (Figure 1). Even selecting retrospectively on COX-2 test error yielded only a tie with the mean. On the 36-compound COX-1 test set, retrospective selection gave a lower error of 1.1629, which would need confirmation on a separate test set.

![On both held-out tests, models selected on validation have higher prediction error than the training mean](../figures/sweep_validation_selected_short_revised.png)

Figure 1. Weighted RMSE for the training mean and the validation-selected model on the fixed publication- and scaffold-separated tests. Lower values indicate better predictions. The COX-1 and COX-2 test sets contain 36 and 268 compounds, respectively. Source: saved model sweep results.

In the development-only check, both representations improved on baseline with molecule-only separation and lost that advantage with joint publication and scaffold separation (Figure 2). This confirms that the modeling pipeline could learn under easier validation conditions. On the stricter COX-2 test split, shuffling labels gave a mean RMSE of 0.9876 compared with 1.0229 for real labels. This control found no advantage from the real labels for the selected configuration and used only five shuffles. On five new splits, the validation-selected COX-2 model edged out the mean by 0.0007–0.0074 pIC50, with test R² at or below zero in all five. The selected COX-1 model lost to the mean each time.

![Cross-validation gains depend on the split used](../figures/diagnostic_gains.png)

Figure 2. Five-fold cross-validation gains on development data, computed as mean-baseline RMSE minus model RMSE. Positive values favor the models. The original fixed test data were excluded.

### Within-publication ranking weakens under scaffold holdout

The pooled within-compound SD across publications was 0.713 pIC50, against the fixed COX-2 baseline RMSE of 0.9705. This estimate comes from 18 compounds with measurements in more than one publication and is indicative. COX-1 lacked enough repeats for an estimate. Centering COX-2 labels within 152 publications accounted for roughly 55% of pooled variance, yet the centered-target diagnostic gave mean within-publication test Spearman of +0.0350 over six strict splits versus −0.0289 for scrambled labels (p = 0.2973).

Figure 3 shows the two split designs for the models trained within publications.

![Within-publication ranking under random and scaffold-separated folds](../figures/scaffold_transfer_contrast.png)

Figure 3. Within-publication out-of-fold Spearman. Panel A compares real labels with scrambled controls under random splits (10 publications) and core-separated splits (3 publications). Panel B pairs both split designs in the three eligible publications. Each dot represents one publication.

When training and evaluation both took place within a publication, random compound splits yielded mean out-of-fold Spearman of +0.2995 versus −0.0694 for scrambled labels (10 publications, paired p = 0.0012). In the three publications that supported both split designs, mean Spearman fell from +0.2203 to +0.0934 under whole-core holdout. All three moved in the same direction, with paired p = 0.084. The whole-core results were inconclusive against scrambled labels (p = 0.31). Only the more scaffold-diverse series could support whole-core folds, so this subset limits what we can infer about transfer across the wider dataset.

### Docking scores show little association with potency

The top redocked celecoxib pose was 0.479 Å from the crystal pose. Across 298 compounds from 94 publications, Spearman correlations with measured pIC50 were −0.044 for negated Vina score, −0.040 for gnina affinity, and +0.070 for gnina’s convolutional affinity (p = 0.45, 0.49, and 0.23). Adding docking scores to Morgan fingerprints on the docked subset yielded RMSE of 0.964 against a subset baseline of 0.892. The redocking control supports pose recovery for celecoxib in its own pocket. The score comparisons give little support for predicting potency across the curated set (Figure 4).

![Scatterplot of Vina docking scores and measured pIC50 for 298 compounds](../figures/docking_vs_pIC50.png)

Figure 4. Vina score versus measured pIC50. More negative raw scores indicate stronger predicted binding. The reported Spearman uses negated scores so higher values indicate stronger predicted binding.

### Matched assays support micromolar activity for specific constituents

Two studies from a shared research group used explicitly recombinant human COX-2 and included celecoxib as a same-assay activity control [3,4]. Demethyleneberberine had IC50 values of 13.46 and 16.79 µM, and palmatine 23.47 and 38.31 µM. Their IC50 values ranged from about 192 to 547 times the respective celecoxib values. Berberine was censored above 100 µM in both studies. The primary preparations were Phellodendron or Zi-shen pill, and the occurrence links for demethyleneberberine and palmatine to the selected Coptis herb remained provisional. Agreement between the two studies provides an estimate of scale under related assay conditions. Independent-laboratory replication remains open.

Li and colleagues reported four constituents at 23.8–58.9 µM against 0.0287 µM for celecoxib, using human COX-2 of unspecified recombinant status [5]. In the supplement, one reported response column was effectively the mean of the other two in all 20 rows, leaving the number of independent replicates uncertain. Cao and colleagues reported cryptotanshinone at 22 µM against celecoxib at 0.050 µM in a human COX-2 assay [6]. The wogonin value we traced to mouse cell homogenate and the peony flower panel with unresolved enzyme species were outside the main comparisons [7,8,14] (Figure 5).

![Published constituent and celecoxib IC50 values shown separately for each assay](../figures/within_assay_potency.png)

Figure 5. Published COX-2 IC50 values by study [3–6]. Red points identify celecoxib. Open points with arrows mark lower bounds. Li used human enzyme with recombinant status unspecified. Timosaponin A-I was an assay companion outside the selected herbs.

### Reported oral exposures are below the corresponding nominal IC50 values

Exact human constituent Cmax/IC50 ratios in the selected studies ranged from 0.000557 to 0.0286, putting total plasma peaks roughly 35–1,795 times below nominal assay IC50 values [5,6,9–13]. For example, cryptotanshinone’s peak concentration was about 23 times higher after the Salvia granular powder than after decoction at the same crude-herb equivalent, yet both exposure ratios were below one [6,13]. Human berberine Cmax was 0.001290 µM after a single 1,000 mg dose [12], yielding a ratio below 0.0000129. Berberine was the only constituent shared between the qualifying recombinant potency panels and the human exposure examples. Every exact constituent ratio used enzyme potency from Li or Cao. The rat examples for demethyleneberberine and palmatine are shown separately (Figure 6).

![Ratios of total plasma peak concentration to assay IC50, separated by species](../figures/exposure_margins.png)

Figure 6. Total plasma Cmax divided by nominal enzyme IC50 for selected preparations. The dashed line marks a ratio of one and the arrow shows berberine’s upper bound. Human and rat observations are shown separately [9–13,15–17].

## Discussion

The models show evidence of ranking compounds inside published chemical series. The deployment question is whether that ranking transfers to a new series, where a screening tool would be most valuable. On the joint holdout, even broad model selection gave baseline-level performance. The centered-target experiment shows that subtracting publication means was insufficient. The paired analysis within publications implicates scaffold transfer, although its three eligible series and p = 0.084 leave the strength of that explanation uncertain. Variation in assay conditions can remain after centering, and the exact-IC50 filter excludes censored inactives. These constraints limit the result to the measurements and evaluation used here.

The most interpretable biochemical evidence comes from constituent and drug measurements generated within the same enzyme assay. The review fell short of the original goal of finding three drugs and three constituents from two selected herbs tested together, and the eligible records were too sparse to serve as a model validation set. The COX-2 results establish activity under the reported assay conditions. For example, the accompanying COX-1 assay in Cao used ovine enzyme, so it cannot establish selectivity between the two human isoforms [6].

The exposure ratios compare total plasma peaks with nominal enzyme concentrations from different studies. Tissue concentrations, unbound fractions, metabolites, and local exposure remain unresolved. The human exposure data also leave a specific gap for the two strongest recombinant-enzyme examples, demethyleneberberine and palmatine. The ratios therefore inform the plausibility of systemic COX-2 engagement for the studied analytes and preparations. Clinical effects of whole preparations remain outside this evidence.

The next test would use several drug controls and authenticated purified constituents in a common human COX-2 assay, with independent replicates and full dose–response curves. Where systemic activity is the hypothesis, the same constituents should have dose- and formulation-matched unbound exposure measurements. A larger panel of independently tested series could support a prespecified scaffold-transfer evaluation.

## Conclusion

The tested models offered no useful improvement over a training-mean baseline under joint publication and scaffold separation. Within-publication ranking improved when compounds were randomly held out, with a suggestive drop under scaffold holdout. The literature supports micromolar inhibition by specific purified compounds. The available oral measurements leave systemic COX-2 engagement unestablished.

## Data and code availability

The repository contains curated ChEMBL tables, split assignments, analysis scripts, saved result files, and figures. The submitted report contains the full diagnostics, assay provenance, and appendices. The short edition reports the existing analyses.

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
