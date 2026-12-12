# Group-level (connected-component) paired bootstrap CIs on weighted test-RMSE gaps - 2026-12-11

## Method

- Resampling unit: connected component (joint publication/scaffold group; the 'component' column of sensitivity_splits.csv). Components are resampled with replacement and all rows of each drawn component are included.
- 5000 replicates, bootstrap seed 20261211, 95% percentile interval on (model weighted RMSE - baseline weighted RMSE). Negative favors the model.
- Same predictions, inverse InChIKey row-count weights and baseline as the row-level run in results/2026-12-11-bootstrap-ci; only the resampling unit differs.
- Test components: COX-2 21 components over 280 rows; COX-1 4 components over 36 rows.
- CPU only. Script: bootstrap_ci_group_2026-12-11.py; numbers: bootstrap_group_results.json. Historical outputs were not modified.

## Results

| Target | Model | Model wRMSE | Baseline wRMSE | Gap | Group-level 95% CI | P(gap<0) | Components |
|---|---|---:|---:|---:|---|---:|---:|
| COX-2 | morgan_random_forest | 1.0403 | 0.9705 | +0.0697 | [+0.0032, +0.1305] | 0.021 | 21 |
| COX-2 | molformer_random_forest | 1.0087 | 0.9705 | +0.0382 | [+0.0006, +0.0661] | 0.024 | 21 |
| COX-1 | morgan_random_forest | 1.4776 | 1.2134 | +0.2643 | [+0.1958, +0.3669] | 0.000 | 4 |
| COX-1 | molformer_random_forest | 1.3183 | 1.2134 | +0.1049 | [-0.0643, +0.3961] | 0.147 | 4 |
| COX-2 | avalon_extra_trees_val_selected | 1.0229 | 0.9705 | +0.0524 | [-0.0048, +0.1157] | 0.035 | 21 |
| COX-1 | maccs_extra_trees_test_selected_ceiling | 1.1629 | 1.2134 | -0.0504 | [-0.4244, +0.4591] | 0.578 | 4 |

## Interpretation

- Group-level intervals are wider than the row-level ones because rows within a connected group are related; they match the group-based split design and are the more conservative reading.
- COX-2: the validation-selected model's interval straddles zero; the Morgan and MoLFormer forests only just exclude it on the positive (worse) side.
- COX-1 (4 components): the Morgan forest interval excludes zero on the worse side; the MoLFormer forest and the test-selected MACCS/ExtraTrees ceiling straddle zero.
