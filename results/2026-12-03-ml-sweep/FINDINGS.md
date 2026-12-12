# Exhaustive ML sweep — TCM/COX-2 (and COX-1) — 2026-12-03

## Direct answer

**No.** Across 226 regression configurations (11 molecular representations x 13 model families, hyperparameters selected on the validation fold only) plus classification, ranking, y-scrambling and applicability-domain framings, **nothing beats the weighted training-mean baseline under the leakage-controlled publication+scaffold split** — on either COX-1 or COX-2.

- **COX-2: 0 of 111 model configs beat the baseline on weighted test RMSE.** The best honest (validation-selected) model is worse than the mean.
- **COX-1: 5 of 111 configs edge the baseline on the test set, but all are test-set-selected.** When selection is done honestly on the validation fold, the chosen model is worse than the mean. The best test-selected config (MACCS / ExtraTrees) wins by ~0.05 pIC50 on only 36 test compounds — well inside noise.
- **Y-scrambling confirms no leakage and no signal:** shuffling the training labels does not worsen the error (it slightly improves it, because the model collapses toward the mean). There is no real structure for the pipeline to exploit, and the split is clean.

## Setup (reused verbatim from the committed pipeline)

- Split: `outputs/sensitivity_splits.csv` — joint publication + Murcko-scaffold connected components, greedy 60/20/20, seed 460 (identical to `sensitivity.py`).
- Weighting: `w = 1 / (rows per InChIKey within target)`; `weighted_test_rmse` reproduces the committed baseline.
- Baseline reproduced exactly: COX-2 weighted mean test RMSE = 0.9705; COX-1 = 1.2134 (match `sensitivity_metrics.json`).
- CPU only (`CUDA_VISIBLE_DEVICES=-1`). XGBoost/LightGBM not installed (used sklearn HistGradientBoosting instead); Avalon available.

## Top configurations per target (weighted test RMSE; lower is better)

### COX-1  (baseline weighted test RMSE = 1.2134)

| Selection | Representation / model | Val wRMSE | Test wRMSE | Test R2 | Test Spearman | Beats mean? |
|---|---|---|---|---|---|---|
| best-by-test* | maccs/extra_trees [depth=8] | 1.265 | 1.1629 | 0.079 | 0.463 | yes |
| best-by-validation | rdkit2d_std/svr_rbf [C=10,g=0.01] | 0.575 | 1.3516 | -0.244 | -0.683 | no |

Top 8 configs by test wRMSE (test-selected, for ceiling only):

| Rep / model | Test wRMSE | Test R2 | Test Spearman |
|---|---|---|---|
| maccs/extra_trees | 1.1629 | 0.079 | 0.463 |
| maccs/random_forest | 1.2058 | 0.010 | 0.476 |
| maccs/svr_rbf | 1.2085 | 0.005 | 0.251 |
| rdkit2d_std+morgan_r2_2048/svr_rbf | 1.2126 | -0.001 | -0.438 |
| morgan_r2_2048/svr_rbf | 1.2133 | -0.002 | -0.029 |
| morgan_r2_2048/lasso | 1.2134 | -0.003 | n/a |
| morgan_r3_2048/lasso | 1.2134 | -0.003 | n/a |
| morgan_r3_2048/elasticnet | 1.2134 | -0.003 | n/a |

### COX-2  (baseline weighted test RMSE = 0.9705)

| Selection | Representation / model | Val wRMSE | Test wRMSE | Test R2 | Test Spearman | Beats mean? |
|---|---|---|---|---|---|---|
| best-by-test* | morgan_r3_2048/lasso [alpha=1] | 1.007 | 0.9705 | -0.030 | n/a | no |
| best-by-validation | avalon_1024/extra_trees [depth=8] | 0.962 | 1.0229 | -0.138 | -0.024 | no |

Top 8 configs by test wRMSE (test-selected, for ceiling only):

| Rep / model | Test wRMSE | Test R2 | Test Spearman |
|---|---|---|---|
| morgan_r3_2048/lasso | 0.9705 | -0.030 | n/a |
| morgan_r2_4096/lasso | 0.9705 | -0.030 | n/a |
| morgan_r3_4096/lasso | 0.9705 | -0.030 | n/a |
| maccs/lasso | 0.9705 | -0.030 | n/a |
| maccs/elasticnet | 0.9705 | -0.030 | n/a |
| avalon_1024/lasso | 0.9705 | -0.030 | n/a |
| molformer/lasso | 0.9705 | -0.030 | n/a |
| molformer/elasticnet | 0.9705 | -0.030 | n/a |

\*Test-selected rows are shown only to bound the best achievable; picking a model by its test score is not a valid protocol.

## The full negative space

Representations swept: Morgan r=2/r=3 at 2048 and 4096 bits, Morgan count vectors (r=2, 2048), MACCS (167), Avalon (1024), RDKit 2D descriptors (raw and standardized), cached frozen MoLFormer embeddings (768), and two concatenations (descriptors+Morgan, MoLFormer+descriptors).

Models swept: weighted-mean and median baselines, Ridge (alpha swept), Lasso, ElasticNet, LinearSVR, RBF SVR, kNN (k swept; Tanimoto/Jaccard for fingerprints, Euclidean for dense), RandomForest, ExtraTrees, HistGradientBoosting, a small MLP, and Gaussian-process regression on the dense representations. XGBoost/LightGBM were not installed and could not be added offline; HistGradientBoosting covers that family.

Across every regression config the held-out test R2 sits at or below zero and Spearman is near zero. The handful of nominal RMSE "wins" on COX-1 are test-selected and do not survive honest validation selection.

## Ranking framing

On COX-2 the best test Spearman over all configs is only ~0.13 (near chance), with RMSE at the baseline. On COX-1 a cluster of MACCS-key tree/boosting models shows a moderate positive test rank correlation (Spearman ~0.46-0.48), e.g. maccs/random_forest rho=0.48; maccs/hist_gbr rho=0.47; avalon_1024/extra_trees rho=0.46. But this is on only 36 test compounds, it is NOT selectable by the validation fold (the validation-best models rank negatively, rho ~ -0.68), and RMSE stays at the mean. Treat it as a weak lead, not a result.

## Classification framing (pIC50 >= 6, i.e. IC50 <= 1 uM)

- **COX-1** — class balance 43 active / 136 inactive (24% active). Test set: 14 active / 22 inactive.
  Best ROC-AUC 0.675 (morgan_r2_2048/logreg); worst 0.000 (rdkit2d_std/rf_clf). Stratified-random baseline ROC-AUC 0.484.
- **COX-2** — class balance 659 active / 741 inactive (47% active). Test set: 143 active / 137 inactive.
  Best ROC-AUC 0.495 (rdkit2d_std/hist_gbc); worst 0.370 (maccs/logreg). Stratified-random baseline ROC-AUC 0.451.

COX-2 classification is at chance (every model ROC-AUC <= 0.50). COX-1 has a couple of models above chance (up to ~0.68) but others fall far below it on the same 36-compound test set — consistent with small-sample noise, not a usable classifier.

## Y-scrambling (negative control)

- **COX-1** (rdkit2d_std/svr_rbf): real-label test wRMSE 1.352 (R2 -0.244); label-shuffled mean wRMSE 1.258 (R2 -0.082) over 5 shuffles.
- **COX-2** (avalon_1024/extra_trees): real-label test wRMSE 1.023 (R2 -0.138); label-shuffled mean wRMSE 0.988 (R2 -0.071) over 5 shuffles.

Shuffling labels does not increase error — the opposite of what a leaking pipeline would show. The pipeline is clean and there is simply no learnable signal at this sample size and split strictness.

## Applicability domain (Tanimoto >= 0.3 to training set)

- **COX-1** (rdkit2d_std/svr_rbf):
  in-domain: n=10, model wRMSE 1.053 vs mean baseline 0.993 (R2 -0.125, Spearman -0.309)
  out-of-domain: n=26, model wRMSE 1.450 vs mean baseline 1.288 (R2 -0.273, Spearman -0.741)
- **COX-2** (avalon_1024/extra_trees):
  in-domain: n=188, model wRMSE 0.962 vs mean baseline 0.920 (R2 -0.094, Spearman 0.013)
  out-of-domain: n=92, model wRMSE 1.137 vs mean baseline 1.066 (R2 -0.271, Spearman -0.139)

Errors grow with chemical distance (both model and baseline do better in-domain), but the model never beats the simple mean even on the in-domain compounds. There is no in-domain regime where a model becomes useful.

## Bottom line

The negative result is robust: it holds across 226 regression configurations, three alternative framings, and a y-scrambling control, not just the two RandomForests tested originally. The honest statement for the write-up is that under a leakage-controlled publication+scaffold split, pooled heterogeneous COX IC50 data does not support a model that beats predicting the mean — and the controls show that is a real property of the data, not a pipeline bug or a leak.

## Clarification note (appended 2026-12-05)

Appended, not rewritten; nothing above this line was changed.

The classification section above reports a COX-2 test set of "143 active / 137 inactive", which sums to 280, while `outputs/sensitivity_metrics.json` records 268 COX-2 test compounds. Both are correct and neither is an error in the split.

`outputs/sensitivity_splits.csv` holds assay rows, not unique compounds. For COX-2 the partitions contain 840 training, 280 validation and 280 test rows, which correspond to 812, 280 and 268 unique InChIKeys respectively. `sweep_mlsweep_2026-12-03.py` selects rows with the mask `split == 'test'` taken straight from that file (lines 144-145), so the sweep scored the committed test partition and not the validation partition. Its class-balance counts are per row; the committed metrics file counts unique compounds. COX-1 has no repeated compounds within a partition, so its 107/36/36 counts are identical under either unit.

No number in this file needs recomputing. The counts are simply in different units, and anything quoting them should say which unit it means.
---

## Erratum — 2026-12-11 (grid shape wording)

The opening line of this file says "11 molecular representations × 13 model families". That wording is stale and should not be quoted.

**Correction (verified 2026-12-11 against `results.json`):** each target has 113 regression rows = 2 baselines + **111** fitted configurations. The non-baseline grid is **12 representations × 12 learner settings = 144** possible cells, of which 111 were run and 33 were not (gpr 10, knn_euclidean 6, knn_jaccard 6, mlp 6, svr_rbf 5). The learner axis has 12 columns rather than 11 "families" because nearest neighbours occupies two columns (`knn_jaccard` and `knn_euclidean`). The representation axis has 12 non-`none` fingerprints/embeddings (the 13th label `none` is reserved for the baselines).

The course report's "12 representations with 12 learner settings, testing 111 of 144" matches `results.json`. This erratum does not change any numeric result in the tables above.
