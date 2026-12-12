# Paired bootstrap CIs on weighted test-RMSE gaps — 2026-12-11

## Method

- Resample test rows with replacement (5000 replicates, bootstrap seed 20261211).
- Weights: inverse InChIKey row-count within target across `sensitivity_splits.csv` (same rule as the sweep).
- Report 95% percentile interval on (model weighted RMSE − baseline weighted RMSE). Negative favors the model.
- Baseline: compound-weighted mean training pIC50.
- Label-noise floor: pooled within-compound cross-publication SD = **0.7127** pIC50 (from `outputs/2026-12-06-label-noise-floor`, 18 compounds).

## Results

| Target | Model | Model wRMSE | Baseline wRMSE | Gap | 95% CI | P(gap<0) | Source |
|---|---|---:|---:|---:|---|---:|---|
| COX-2 | `morgan_random_forest` | 1.0403 | 0.9705 | +0.0697 | [+0.0464, +0.0932] | 0.000 | sensitivity_held_out_predictions.csv |
| COX-2 | `molformer_random_forest` | 1.0087 | 0.9705 | +0.0382 | [+0.0136, +0.0618] | 0.002 | sensitivity_held_out_predictions.csv |
| COX-1 | `morgan_random_forest` | 1.4776 | 1.2134 | +0.2643 | [+0.1827, +0.3457] | 0.000 | sensitivity_held_out_predictions.csv |
| COX-1 | `molformer_random_forest` | 1.3183 | 1.2134 | +0.1049 | [+0.0086, +0.2083] | 0.016 | sensitivity_held_out_predictions.csv |
| COX-2 | `avalon_extra_trees_val_selected` | 1.0229 | 0.9705 | +0.0524 | [+0.0180, +0.0862] | 0.002 | retrained with sweep_mlsweep_2026-12-03.py hyperparameters (n_estimators=300, max_depth=8, min_samples_leaf=2, max_features=0.5, random_state=460) |
| COX-1 | `maccs_extra_trees_test_selected_ceiling` | 1.1629 | 1.2134 | -0.0504 | [-0.2726, +0.1481] | 0.680 | retrained with sweep hyperparameters; paper reports 1.1629 as test-selected ceiling |

## Interpretation

- COX-2 validation-selected (Avalon/ExtraTrees) gap 95% CI [+0.0180, +0.0862]. Entirely above zero: consistent with the model being **worse** than the mean, not with a useful improvement.
- COX-2 Morgan forest gap CI [+0.0464, +0.0932]; MoLFormer forest [+0.0136, +0.0618]. Both exclude zero on the positive side.
- Scale: noise floor 0.713 pIC50 vs COX-2 baseline RMSE 0.9705. The gaps are small on an absolute scale but their intervals do not support improvement over the mean under the joint holdout.
- Lowest COX-2 test wRMSE among 111 configs tied the baseline at **0.9705** (several Lasso configs in `outputs/2026-12-03-ml-sweep/results.json`).
- COX-1 baseline weighted test RMSE = **1.2134**.

## Sources / non-modification

- Did not modify any historical FINDINGS.md or result JSON under other dated folders.
- Script: this file's companion `bootstrap_ci_2026-12-11.py` copied beside the outputs.
