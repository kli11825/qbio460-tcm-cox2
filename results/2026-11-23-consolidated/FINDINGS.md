# Can molecular similarity and published COX-2 measurements support a TCM–drug comparison?

**Kevin Li and Andy Wu · QBIO 460 · Consolidated final analysis · 23 November 2026**

## 1. Answer and scope

Some purified constituents associated with the selected herbs inhibit human COX-2 in vitro, but the available compatible assays place them below celecoxib in potency. Available dose-specific human plasma exposure examples are also below their nominal enzyme IC50s. Neither occurrence in a plant nor an in-vitro effect establishes an effect after oral use. The molecular models did not outperform a training-mean baseline under publication/scaffold separation and cannot fill the experimental gaps.

This is an exploratory computational and literature project, not newly performed laboratory work or a clinical comparison. The original six reference drugs (ibuprofen, naproxen, diclofenac, indomethacin, celecoxib and meloxicam) and 14 candidate constituents are retained. The five herbs are *Scutellaria baicalensis*, *Coptis chinensis*, *Glycyrrhiza uralensis*, *Paeonia lactiflora*, and *Salvia miltiorrhiza*. Additional compounds enter only as qualified literature evidence or same-assay companions. The conclusions concern particular molecules, preparations and endpoints, not an efficacy ranking of TCM as a whole.

The biological question is: **which selected compounds show measured activity, how do they compare with controls in matching assays, how reproducible are those findings, and what can the models reliably add?** Kevin's revised reporting goal is **"one drug activity control plus several constituents in the same human recombinant COX-2 assay." Huai 2019 and Wang 2021 qualify as the main panels; Li 2026 is near-qualifying.** The original three-drug/three-constituent/two-herb goal was not met. This is an explicitly retrospective relaxation to describe what the bounded literature supports, not a claim that new evidence met the original goal. The external-model gate remains unmet; no model training or external evaluation is authorized or performed. Zhou is confined to Appendix A as provisional evidence. See [CHANGELOG.md](CHANGELOG.md) for this amendment.

## 2. Data, provenance and scientific controls

The original saved analysis standardized 4,934 structures and retained 9,053 experiment records after removing 15 exact duplicates. Its explicit human-enzyme/context/target/source filters retained 1,662 measurements and 1,660 within-assay compound labels. Exclusion reasons can overlap, so their counts should not be summed. Exact IC50 values are transformed as `pIC50 = -log10(IC50 in mol/L) = 6 - log10(IC50 in uM)`; inequalities, nd, percent inhibition, binding and missing values retain their distinct meanings.

The evidence chain is **herb species/part → constituent occurrence → chemical form/structure → assay target/species/conditions → measurement → primary publication**. A failure at any link restricts the claim. The saved ChEMBL query requested exact numeric nM IC50 records for COX-1/CHEMBL221 and COX-2/CHEMBL230; completeness for that filter is not coverage of all biology. A large nominal COX-2 cohort describing PTGES was excluded. A development cohort compiled from a review with constant validation labels was rejected and archived; its scores are not final performance. Database copies and repeated citations do not become independent experiments.

This report combines the original model analysis, the 11-17 panel and completed development-only diagnostics, the v1 cache/provenance screen, v2 full-paper resolution and v3 exposure analysis. The new v3.1 hostile audit independently recalculates all 24 exposure records, rechecks nine v2 measurements against primary papers, and preserves 22 numeric exposure rows plus two missing-exposure rows. Original folders are unchanged; hashes and exact file links are in [input_manifest.json](input_manifest.json). [The explicit errata](../../followup/2026-11-23-hostile-audit-v3.1/ERRATA.md) records corrections instead of silently rewriting history.

The search stays bounded. v1 queried the existing cache and targeted sources; v2 resolved priority full papers; v3 added an 18-entry screen that reuses papers and includes generic/search entries. It is not 18 new primary papers or a systematic review. This audit checks citations already used rather than opening a new efficacy search. Negative search findings mean 'not established in this bounded project,' not 'does not exist.' The original maximum of 40 additional screened papers / 20 eligible studies was a cap, not evidence of exhaustive coverage.

## 3. Representations and original model results

Morgan fingerprints use RDKit radius 2, 2,048 bits and chirality. Frozen pretrained MoLFormer embeddings use the official `ibm-research/MoLFormer-XL-both-10pct` compatibility revision `7b12d946c181a37f6012b9dc3b002275de070314`, official pooler output, deterministic evaluation and seed 460. The saved weights were hash-verified; the original verification manifest records the checksum and environment. This is a pretrained representation with a downstream Random Forest, not a foundation model trained for this course project. Possible PubChem/ZINC pretraining overlap is not excluded.

PCA, nearest-reference comparisons and k-means summarize 20 compounds; they do not test anti-inflammatory efficacy. Morgan Tanimoto and MoLFormer cosine scores have different scales. A visually close point or nearest drug is a structural hypothesis, not a measured mechanism or potency. PCA retains only part of either representation, and silhouette-based k selection is descriptive.

![Saved molecular representation PCA](figures/representation_pca.png)

The strict single-assay feasibility gate failed for both COX targets, so no single-assay supervised performance is claimed. Separately, the saved cross-study sensitivity analysis retains separate assay rows, gives each compound total weight one, excludes project/reference connectivity identities, and jointly separates publications and Murcko scaffolds. Its 200-tree forests select depth 8 or unlimited on validation RMSE only. No held-out results were used to retune this consolidation.

COX-1 has 107/36/36 train/validation/test compounds (179 total); COX-2 has 812/280/268 (1,360 total). Residual laboratory, assay, substrate and source-selection effects remain. RMSE is in pIC50 units; Spearman below is an unweighted row metric.

| Target | Model | Weighted test RMSE (pIC50) | Row Spearman |
| --- | --- | --- | --- |
| COX-1 | weighted training mean | 1.213 | undefined (constant prediction) |
| COX-1 | morgan random forest | 1.478 | -0.632 |
| COX-1 | molformer random forest | 1.318 | -0.267 |
| COX-2 | weighted training mean | 0.971 | undefined (constant prediction) |
| COX-2 | morgan random forest | 1.040 | -0.163 |
| COX-2 | molformer random forest | 1.009 | -0.029 |

![Fixed held-out model comparison](figures/model_holdout.png)

**Neither representation beats the training mean on either fixed held-out target, and learned-model test rank correlations are nonpositive.** Seed predictions remain archived as unreliable exploratory outputs; they are not substituted for measurements or used to rank herbal efficacy. Metric uncertainty is recorded in the original sensitivity results, but their bootstrap intervals use different row/component summaries and do not justify a new superiority claim.

## 4. What the 11-17 follow-up adds

Five-fold diagnostics use original development data only and compare molecule-only splits with connected publication/scaffold splits. Gain is mean-baseline RMSE minus model RMSE, so positive is better than the baseline. The saved diagnostics are complete and all folds were scored.

| Target | Holdout | Representation | RMSE gain vs mean | Permutation p | Holm p |
| --- | --- | --- | --- | --- | --- |
| COX-1 | molecule | morgan | 0.1731 | not run | not run |
| COX-1 | molecule | molformer | 0.0704 | not run | not run |
| COX-1 | publication + scaffold | morgan | -0.0598 | 0.57 | 1.0 |
| COX-1 | publication + scaffold | molformer | -0.0911 | 1.0 | 1.0 |
| COX-2 | molecule | morgan | 0.1526 | not run | not run |
| COX-2 | molecule | molformer | 0.1953 | not run | not run |
| COX-2 | publication + scaffold | morgan | -0.0777 | 0.98 | 1.0 |
| COX-2 | publication + scaffold | molformer | -0.0205 | 0.01 | 0.04 |

![Development-only diagnostic gains](figures/diagnostic_gains.png)

All four publication/scaffold gains are negative, although molecule-only gains are positive. The observed COX-2 MoLFormer gain is unusual under the specified within-assay shuffled-label null (99 permutations; raw p=0.01, Holm-adjusted p=0.04 across four tests). This does not make its negative gain useful prediction: the null asks a different question than whether a model beats the mean. These are exploratory diagnostics on previously inspected development data, not an independent external test. The notebook re-derives p-values and Holm adjustment from saved null gains without rerunning or tuning models.

## 5. Measured activity: compare within each assay

**Main qualifying panels: Huai 2019 and Wang 2021.** Both papers explicitly identify human recombinant COX-2 and measure purified standards alongside the single drug activity control, celecoxib, within their respective functional assays. Huai has four constituents (demethyleneberberine, palmatine, berberine and timosaponin A-I); Wang has three (demethyleneberberine, palmatine and berberine). Huai supplies three exact constituent IC50s and one censored result; Wang supplies two exact constituent IC50s and one censored result. Berberine >100 uM is retained as a weak/censored finding, so qualifying as a panel does not imply that all constituents are active. Glipizide is a binding-screen control and zileuton is a LOX-5 control; neither is an additional COX-2 drug activity control.

These are Phellodendron/Zi-shen pill studies, not Coptis-material experiments. The relaxed goal permits a within-assay molecular comparison without requiring material from two selected herbs. It does not establish a verified Coptis panel: demethyleneberberine and palmatine links to Coptis remain provisional; berberine occurrence in Coptis has separate project-manifest support. Huai's timosaponin A-I is an Anemarrhena companion outside the five selected herbs. Related authorship also limits claims of independent replication.

For exact values, the ratio is constituent IC50 divided by its same-assay celecoxib IC50; larger means weaker inhibition under those conditions. These are descriptive point-estimate ratios. They are not standardized clinical doses, fold changes in clinical benefit, or pooled cross-study tests. No uncertainty interval is invented when replicate basis or covariance is unknown.

| Study / assay | Compound | COX-2 IC50 (uM) | IC50 / same-assay celecoxib |
| --- | --- | --- | --- |
| Huai 2019 | demethyleneberberine | 16.79 | 193.0 |
| Huai 2019 | palmatine | 23.47 | 269.8 |
| Huai 2019 | berberine | >100 | >1149.4 |
| Huai 2019 | timosaponin A-I | 64.34 | 739.5 |
| Wang 2021 | demethyleneberberine | 13.46 | 192.3 |
| Wang 2021 | palmatine | 38.31 | 547.3 |
| Wang 2021 | berberine | >100 | >1428.6 |
| Li 2026 | paeoniflorin | 23.8 | 829.3 |
| Li 2026 | albiflorin | 53.2 | 1853.7 |
| Li 2026 | glycyrrhizic acid | 54.1 | 1885.0 |
| Li 2026 | glycyrrhetinic acid | 58.9 | 2052.3 |
| Cao 2010 | cryptotanshinone | 22 | 440.0 |

![Study-separated exact COX-2 measurements](figures/within_assay_potency.png)

**Near-qualifying case: Li 2026.** It has exactly one celecoxib activity control (0.0287 uM) and four purified monomers in the same reported human COX-2 PGE2 EIA: paeoniflorin 23.8, albiflorin 53.2, glycyrrhizic acid 54.1 and glycyrrhetinic acid 58.9 uM (about 829-2,052-fold weaker than the control). These monomers are peony/licorice-associated, spanning two selected herbs at the occurrence level. The paper identifies Cayman **human COX-2 enzyme** (No. 0692731), but does not explicitly certify recombinant origin. That missing certification keeps Li near-qualifying under the revised **human recombinant** wording; it does not establish a non-recombinant enzyme. Paper-specific forms remain qualified, especially glycyrrhetinic acid, and the supplement has the replicate concern below. Its monomer EIA is distinct from the fraction fluorescence assay and separate control. [Li et al. 2026](https://doi.org/10.3389/fchem.2026.1912431), PDF pp. 3-4, 11 / sections 2.5.2 and 3.8.1.

The supplementary labelled third value equals the mean of the first two in 19 of 20 monomer rows; the other differs by 0.0005. This unresolved pattern prevents treating three columns as independent replicates. Descriptive five-concentration four-parameter refits give about 26.3, 59.6, 61.4 and 64.9 uM for the four constituents and 0.0268 uM for celecoxib; the latter's upper asymptote hits the imposed bound. Refits support only a descriptive curve check, not independent replication or valid three-replicate uncertainty.

![Descriptive fits to the published supplement](figures/supplement_curves.png)

Huai and Wang explicitly report human recombinant COX-2. Demethyleneberberine and palmatine require about 193/270 times celecoxib in Huai and 192/547 times in Wang. Berberine remains >100 uM, not an exact value. Timosaponin A-I is a Huai companion outside the five herbs. Huai uses PGE2 mass spectrometry; Wang uses kit EIA. They share a research group and are not independent-laboratory replication. The papers' plant material is Phellodendron/Zi-shen pill, not Coptis. Berberine occurrence in Coptis is supported separately by the project manifest; palmatine/demethyleneberberine Coptis links remain provisional. [Huai 2019](https://doi.org/10.1016/j.jep.2019.111900), PDF pp. 2-3, 8; [Wang 2021](https://doi.org/10.1016/j.phymed.2021.153813), PDF pp. 2, 4, 7.

Cao's human COX-2 assay reports cryptotanshinone 22 uM and celecoxib 0.05 uM (440-fold). Isoliquiritigenin's 23% inhibition at 10 uM is not an IC50. COX-1 is ovine, so it cannot support a human selectivity ratio. Functional testing followed a binding screen; unselected compounds cannot be labeled inactive. Possible shared celecoxib/resveratrol controls with a later methods paper do not count as independent replications. [Cao et al. 2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC2860736/), Tables 2-3; historical machine key `zhang2010` is retained in records only.

Zhou's provisional flower-standard panel, including all quantitative comparisons involving its control, is presented only in **Appendix A**. It is excluded from the main qualifying panels.

The apparent multi-drug wogonin panel was rejected after tracing the source. Singh cites comparison values, and wogonin 46 uM traces to Chi's mouse RAW264.7 homogenate, not purified human enzyme. Four displayed drug names and a shared table do not prove a shared experiment. The full-paper audit preserves this exclusion. Chen's isoliquiritigenin result has an unresolved enzyme origin; cell-expression, extract, binding and animal studies remain supporting evidence only.

## 6. Exposure: presence is separate from a systemic effect

Occurrence evidence answers whether a constituent is present; enzyme inhibition answers whether it can inhibit a target in vitro; exposure asks whether the measured analyte reaches relevant concentrations after a specific preparation and dose. These questions need separate evidence. The corrected [presence-versus-effect records](presence_vs_effect_corrected.csv) retain provisional links and missing exposure rather than turning them into binary efficacy judgments.

`Cmax (uM) = Cmax (ng/mL) / MW (g/mol)`; for mg/L multiply by 1,000 first. `Margin = total plasma Cmax / nominal enzyme IC50`. An IC50 >100 uM gives an upper bound on the margin, not an exact estimate. This pairs different PK and enzyme studies by named analyte; exact chemical form, assay unbound concentration and tissue concentration are not fully matched. It is a conditional exposure screen, not a pharmacokinetic/pharmacodynamic model or evidence of clinical target engagement.

| Analyte | Potency assay | Exposure species | Cmax (uM) | Total Cmax / IC50 | Oral preparation / dose |
| --- | --- | --- | --- | --- | --- |
| celecoxib | Li 2026 | human | 1.8485 | 64.406 | 200 mg capsule, fasting, n=36 |
| celecoxib | Cao 2010 | human | 1.8485 | 36.969 | 200 mg capsule, fasting, n=36 |
| celecoxib | Wang 2021 | human | 1.8485 | 26.406 | 200 mg capsule, fasting, n=36 |
| celecoxib | Huai 2019 | human | 1.8485 | 21.247 | 200 mg capsule, fasting, n=36 |
| paeoniflorin | Li 2026 | human | 0.3457 | 0.014525 | 7.5 g Ma-Zi-Ren-Wan, n=8 in this dose group; 23 total |
| albiflorin | Li 2026 | human | 0.20142 | 0.003786 | 7.5 g Ma-Zi-Ren-Wan, n=8 in this dose group; 23 total |
| glycyrrhizic acid | Li 2026 | human | 0.030137 | 0.00055707 | 75 mg oral glycyrrhizin, n=6 healthy men |
| glycyrrhetinic acid | Li 2026 | human | 0.42554 | 0.0072247 | 75 mg oral glycyrrhizin, n=6 |
| glycyrrhetinic acid | Li 2026 | human | 1.6868 | 0.028639 | 200 mg glycyrrhizic acid in licorice candy, n=6; mean +/- SEM 187 ng/mL |
| berberine | Huai/Wang | human | 0.0012901 | <1.2901e-05 | 1,000 mg single oral dose, n=44; median (IQR 0.218-1.13); females 0.851, males 0.238 ng/mL |
| demethyleneberberine | Huai 2019 | animal (rat) | 0.95051 | 0.056612 | 40 mg/kg intragastric, rats; F 5.92% at this dose (2.44% at 20 mg/kg) |
| demethyleneberberine | Wang 2021 | animal (rat) | 0.95051 | 0.070617 | 40 mg/kg intragastric, rats; F 5.92% at this dose (2.44% at 20 mg/kg) |
| palmatine | Huai 2019 | animal (rat) | 2.5823 | 0.11003 | 60 mg/kg Huangteng total alkaloids, oral; Cmax 0.91 +/- 0.06 mg/L; F 10.98% |
| palmatine | Wang 2021 | animal (rat) | 2.5823 | 0.067405 | 60 mg/kg Huangteng total alkaloids, oral; Cmax 0.91 +/- 0.06 mg/L; F 10.98% |
| timosaponin A-I | Huai 2019 | not established | not found | not calculated | not available |
| cryptotanshinone | Cao 2010 | human | 0.021491 | 0.00097687 | TD: equivalent 20 g crude Salvia per dose, 24-subject crossover; 260 g is preparation batch only |
| cryptotanshinone | Cao 2010 | human | 0.49501 | 0.0225 | GP: equivalent 20 g crude Salvia per dose, 24-subject crossover; 260 g is preparation batch only |

![Human and animal exposure margins kept separate](figures/exposure_margins.png)

The human non-drug exact margins span 0.000557-0.0286, about 35-1,795-fold below these nominal IC50s; berberine is <0.0000129, a separate >77,512-fold bound. Rat demethyleneberberine and palmatine are not substitutes for human PK. The absence of a matching timosaponin A-I Cmax is an unresolved evidence gap, not evidence of zero absorption. The provisional glycoside comparison is in Appendix A.

Celecoxib's labelled human 705 ng/mL corresponds to 1.848 uM total. With a rough 3% unbound assumption, estimated free Cmax is 0.05545 uM: margins against Li/Cao/Wang/Huai are 1.93/1.11/0.792/0.637. These are estimates, not measured free peaks. Human absolute bioavailability remains undetermined; the 22-40% capsule result is **dog** data. [FDA label](https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/020998s058lbl.pdf), Table 4 / section 12.3; [Paulson](https://pubmed.ncbi.nlm.nih.gov/11303053/).

The Hu 2017 formula study provides the human peony-glycoside examples (7.5 g group n=8). Suzuki provides parent glycyrrhizin and circulating glycyrrhetinic acid after 75 mg glycyrrhizin. Gunnarsdottir provides the higher metabolite example after 200 mg in licorice, as mean individual calculated peaks. Blocher provides median human berberine Cmax after 1,000 mg in 44 adults. Xing compares formulations each equivalent to 20 g crude Salvia; 260 g was a preparation batch. Sources, locators and verification status are in [source_registry.json](source_registry.json) and the linked PK references below.

These low margins weigh against an uncomplicated direct systemic COX-2 mechanism at the tested doses. They do not exclude tissue accumulation, active metabolites, local intestinal actions, repeated-dose effects or other targets, and do not show that greater dosing would be effective or safe. Rat absolute F and human Cmax are labelled separately; Cmax is not absolute bioavailability. The analyte caveat for isoquercetin-derived quercetin is retained in Appendix A.

## 7. Reproducibility on a fold scale

The requested rubric is retrospective and descriptive: `max(IC50)/min(IC50) <=3` is consistent, >3 to <=10 is same scale, and >10 is discordant. It has no calibrated error rate and does not establish assay equivalence. Apply thresholds to unrounded folds. The main figure contains all six celecoxib pairs among Li, Cao, Huai and Wang plus the two repeated-alkaloid comparisons. Four additional pairs involving Zhou are confined to Appendix A; all ten control pairs remain in the saved records.

![Main assay-control pairs and repeated-alkaloid folds](figures/fold_agreement.png)

Li/Huai is 3.031-fold, so 'same scale' despite rounding close to 3. The other five main control pairs are consistent on this rubric. Assay method, substrate, incubation, interference and chemical-form differences remain possible explanations for variation, not demonstrated causes. Agreement on a numerical scale does not certify recombinant origin for Li or make heterogeneous assays interchangeable.

Demethyleneberberine's Huai/Wang IC50 fold is 1.247 and its control-normalized ratio fold is 1.004. Palmatine's are 1.632 and 2.029. Both are consistent on this numerical rubric, while method differences and same-group authorship still prevent pooling or claiming independent replication. Berberine's two >100 uM observations are compatible censored findings with no exact fold. The unresolved cross-study peony-glycoside comparison is retained in Appendix A.

The original cache's celecoxib 6-2,160 nM spread is 360-fold across 21 assay IDs, not 21 authenticated independent replications. Its purpose is to motivate provenance review. It is not combined with primary paper point estimates into a reproducibility significance test.

## 8. Gates, limitations and conclusion

The original matched target was one shared assay with >=3 conventional reference drugs and >=3 constituents spanning >=2 selected herbs. **Original goal: not met.** Each accepted activity assay has one drug activity control, leaving the multi-drug requirement unmet; cited comparison values, binding controls and drugs tested on another target do not fill that gap. The main Huai/Wang material also does not establish a two-selected-herb panel.

Kevin has explicitly relaxed the reporting goal to **"one drug activity control plus several constituents in the same human recombinant COX-2 assay." Relaxed goal: met by Huai 2019 and Wang 2021**, with the Phellodendron material and provisional Coptis links stated throughout. Li is near-qualifying: one control and four purified monomers in a reported human enzyme EIA, without explicit recombinant certification and with unresolved replicate independence. This transparent retrospective change describes the smaller controlled comparisons the bounded literature actually supplies. It does not retroactively satisfy the original goal, certify herb links or establish comparative clinical efficacy. See [panel_assessment.json](panel_assessment.json) for the separate original, relaxed and external-model statuses.

The optional external evaluation required >=30 verified unique compounds across three independent publications, three compatible assay groups with >=5 compounds each, and five verified TCM constituents spanning two herbs. The apparent union contains only 25 exact-IC50 candidate names including provisional Zhou species and unresolved structures, or 15 names excluding Zhou. These are name-level upper bounds, not certified eligible identities; the original v2 'strict human' label is corrected. Huai/Wang are related studies, several herb/form links remain unresolved, and a binding-screen-selected sample is not representative. **External-model gate: not met; no external model test run.**

The main limitations are heterogeneous assay conditions, incomplete original-experiment authentication beyond reviewed sources, provisional paper-specific chemical identities, no validated matched multi-drug panel, non-independent or unclear replicate reporting, publication/selection bias, dose/formulation differences, unmeasured tissue/free exposure, and a bounded search with incomplete discovery logging. Fold thresholds and modeling gates are practical project rules, not power analyses. The relaxed reporting goal is a user-authorized retrospective amendment, not a new discovery or a model-feasibility criterion. The supplementary replicate pattern remains unexplained. No wider literature search, model training, new architecture, wet-lab work or favorable-seed search was added.

**Conclusion:** the strongest result is a controlled statement of what the evidence supports. Some selected-herb-associated purified compounds show measured COX-2 inhibition, generally at much higher same-assay concentrations than celecoxib. Available human oral-exposure examples do not demonstrate systemic COX-2 engagement at those potencies. Repeated alkaloid point estimates agree on a fold scale, but stronger reproducibility claims remain limited by methods, identities and related authorship. The models describe chemical space and reveal how optimistic molecule-only validation can be; they do not currently add reliable external potency predictions. This is evidence about the limits of a defensible comparison, not a clinical judgment about whole herbs.

## 9. Reproduction, sources and remaining decisions

From the project root, run `.\.venv\Scripts\python.exe -B audit_consolidate.py build`, then `.\.venv\Scripts\python.exe -B audit_consolidate.py verify`. The build reads the frozen v3.1 audit without rewriting it. The verification command runs `test_science.py`, `test_followup.py`, the consolidation checks and the notebook; it writes fresh logs and [verification.json](verification.json). No downloads or model training occur. [consolidated_analysis.ipynb](consolidated_analysis.ipynb) recomputes conversions, ratios, folds, permutation p-values and gates from saved records. [consolidated_analysis.html](consolidated_analysis.html) is its rendered, executed reading copy. All code cells execute sequentially in a fresh in-process IPython namespace because the Windows sandbox denied Jupyter's temporary connection-file ACL update; no permissions were relaxed. Notebook execution is not an independent rerun of historical model fitting.

Primary PK references: [Hu 2017, Table 2](https://doi.org/10.15806/j.issn.2311-8571.2016.0050); [Suzuki 2017 abstract](https://analyticalsciencejournals.onlinelibrary.wiley.com/doi/10.1002/bmc.4032); [Gunnarsdottir 1997 Table 1](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1111/j.1600-0773.1997.tb00010.x); [Blocher 2025 Table 1](https://ascpt.onlinelibrary.wiley.com/doi/10.1002/cpt.3454?af=R); [Li 2023 rat/mouse Tables 5-6](https://pmc.ncbi.nlm.nih.gov/articles/PMC10708275/); [Liu 2017 palmatine abstract](https://pubmed.ncbi.nlm.nih.gov/29098836/); [Xing 2017 Table 2](https://www.nature.com/articles/s41598-017-02747-4.pdf); [Stopa 2017 Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5214567/). Background rat paeoniflorin F is reported in [Yu 2019](https://www.frontiersin.org/journals/pharmacology/articles/10.3389/fphar.2019.00268/full). The source registry explicitly flags incompletely specified or unverified background citations; none supplies a newly admitted primary potency.

Representation/database references: [Ross et al. 2022](https://doi.org/10.1038/s42256-022-00580-7), [ChEMBL 2023 database paper](https://doi.org/10.1093/nar/gkad1004), [RDKit documentation](https://www.rdkit.org/docs/GettingStartedInPython.html). [Molecular weights](molecular_weights.csv) link individual PubChem records; mass matching does not verify identity.

Full retained records: [experimental measurements](experimental_measurements.csv), [conditional within-assay ratios](within_assay_ratios.csv), [audited exposure records](exposure_records_corrected.json), [all fold calculations](fold_calculations.csv), [gate reassessment](gate_reassessment.json), [original nearest-reference outputs](nearest_reference_drugs.csv), and [original provenance](../../verification.json). Additional saved diagnostics: [Morgan similarities](figures/morgan_similarity.png), [MoLFormer similarities](figures/molformer_similarity.png), [label/chemistry shifts](figures/distribution_diagnostics.png). Original snapshots: [core](../../FINDINGS.md), [11-17 panel](../../followup/2026-11-17-cox2-panel-v1/FINDINGS.md), [v1](../../followup/2026-11-23-evidence-expansion-v1/FINDINGS.md), [v2](../../followup/2026-11-23-paper-resolution-v2/FINDINGS.md), [v3](../../followup/2026-11-23-bioavailability-v3/FINDINGS.md).

Kevin's panel and appendix decisions have been applied; [CHANGELOG.md](CHANGELOG.md) records the revision and links the preserved prior report. Only any instructor-specific submission format/length remains a presentation preference. Historical species, paper-specific forms and labelled-replicate independence remain unresolved evidence questions; no wider search or model training was undertaken to resolve them.

## Appendix A. Zhou 2023: provisional panel and cross-study comparisons

**Excluded from the qualifying main panels.** Zhou's historical paper does not certify enzyme species. The current S0168 manufacturer's human-enzyme description does not establish the historical kit's species. The reported celecoxib IC50 is 0.44 uM versus Li's 0.0287 uM: **15.331-fold higher (about 15x weaker)**, discordant under the descriptive >10-fold rule. This is an assay-control discrepancy, not proof of an erroneous paper or a basis for scaling missing effects into exact potencies. [Zhou 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10407147/), section 2.9 / Table 3; [Li 2026](https://doi.org/10.3389/fchem.2026.1912431), monomer EIA.

The flower-standard panel reports isoquercitrin 3.42 uM versus celecoxib 0.44 uM (7.77-fold). Paeoniflorin and albiflorin are nd, without usable detection limits; their Li exact values cannot be converted into cross-study folds against nd. Differences in plant part alone cannot explain a discrepancy for the same purified chemical. Flower observations do not establish medicinal-root composition, and chemical form remains qualified.

| Study / assay | Compound | COX-2 IC50 (uM) | IC50 / same-assay celecoxib |
| --- | --- | --- | --- |
| Zhou 2023* | quinic acid | nd; no limit established | not calculable |
| Zhou 2023* | gallic acid | 417.3 | 948.4 |
| Zhou 2023* | oxypaeoniflorin | nd; no limit established | not calculable |
| Zhou 2023* | methyl gallate | 17.92 | 40.7 |
| Zhou 2023* | kaempferol-3,7-diglucoside | nd; no limit established | not calculable |
| Zhou 2023* | isorhamnetin-3,7-diglucoside | 378.23 | 859.6 |
| Zhou 2023* | albiflorin | nd; no limit established | not calculable |
| Zhou 2023* | paeoniflorin | nd; no limit established | not calculable |
| Zhou 2023* | ethyl gallate | 13.42 | 30.5 |
| Zhou 2023* | astragaloside | 364.77 | 829.0 |
| Zhou 2023* | 1,2,3,6-tetra-O-galloyl-beta-D-glucopyranose | 3.92 | 8.9 |
| Zhou 2023* | ellagic acid | 4.62 | 10.5 |
| Zhou 2023* | isoquercitrin | 3.42 | 7.8 |
| Zhou 2023* | 1,2,3,4,6-pentagalloyl glucose | 4.09 | 9.3 |
| Zhou 2023* | isorhamnetin-3-O-glucoside | 285.7 | 649.3 |
| Zhou 2023* | celecoxib | 0.44 | 1.0 |

![Appendix: provisional Zhou potency panel](figures/zhou_appendix_potency.png)

Zhou/Cao is 8.8-fold; Zhou/Wang and Zhou/Huai are 6.286- and 5.057-fold, respectively ('same scale'). The species qualification applies to every pair involving Zhou; no pooling or control-based rescaling is justified.

![Appendix: provisional Zhou control-fold comparisons](figures/fold_agreement_zhou_appendix.png)

For completeness, the saved conditional exposure comparisons using Zhou's potencies are below. Celecoxib's total Cmax/IC50 is 4.201 and its estimated free margin is 0.126; these do not certify the enzyme species or establish target engagement. No matching intact-isoquercitrin Cmax was found in the bounded project.

| Analyte | Potency assay | Exposure species | Cmax (uM) | Total Cmax / IC50 | Oral preparation / dose |
| --- | --- | --- | --- | --- | --- |
| celecoxib | Zhou 2023* | human | 1.8485 | 4.201 | 200 mg capsule, fasting, n=36 |
| isoquercitrin | Zhou 2023* | human Cmax for the intact glycoside not found | not found | not calculated | not available |

The 9.2 uM after isoquercetin in [Stopa 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5214567/) is total quercetin after enzymatic hydrolysis, not intact isoquercitrin or free quercetin. It remains excluded as a substitute exposure value. Original measurements, all control folds and exposure rows are retained unchanged in the linked data files; appendix placement is an evidentiary qualification, not data deletion.
