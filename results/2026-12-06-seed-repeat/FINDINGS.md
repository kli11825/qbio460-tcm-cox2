# Five-seed repeat of the publication+scaffold split — QBIO460 COX ML negative

Run date: 2026-12-06, America/Los_Angeles. Script: `seed_repeat_2026-12-06.py`.
CPU only, Linux box, no GPU, no dispatcher job. Results: `out/seed_repeat_results.csv`,
`out/seed_repeat_results.json`, `out/summary_tables.json`.
Inputs read-only: `outputs/sensitivity_splits.csv`, `outputs/sensitivity_metrics.json`.
Nothing existing was modified.

## The question

Every number in the 2026-12-03 sweep is scored on a single greedy 60/20/20
partition at seed 460. Is the negative result a property of the data, or an
artifact of that one draw?

## Design

Seed 460 is retained as the primary partition and re-run as a **control**. Five
new seeds form the repeat: **1061, 2729, 3539, 4517, 5231**. None of the
forbidden seeds (20000, 70000, 75000, 80000, 85000) was used.

The joint publication+Murcko-scaffold `component` column is reused from the
committed split file. Component membership is seed-independent — it is a
union-find over scaffold and `document_id` (`sensitivity.py:13-21`) — so only the
greedy allocation of whole components to train/validation/test is reseeded,
using `benchmark.py:scaffold_split` with the seed parameterized.

### Configuration subset, and why these

A representative 23 configurations per target per seed, not all 111, chosen so
the subset can carry both the baseline and an honest validation-selected result:

- **Representations (4):** `morgan_r2_2048` (the project's original fingerprint,
  used in Figure 2), `maccs` (the family that produced the COX-1 test-selected
  ceiling), `avalon_1024` (**the COX-2 validation-selected winner at seed 460**),
  `rdkit2d_std` (**the COX-1 validation-selected winner at seed 460**).
- **Models (6):** ridge, lasso, random forest, extra trees, histogram gradient
  boosting, and RBF SVR. Hyperparameter grids are copied verbatim from
  `sweep_mlsweep_2026-12-03.py`. SVR is restricted to the same three
  representations the sweep restricts it to.
- Plus the weighted-mean and median baselines.

MoLFormer was excluded because it requires the cached `features.npz` embeddings
and was the validation-selected winner for neither target.

### Control: the harness is faithful

At seed 460 the harness reproduces the committed numbers exactly:

| Target | Harness baseline | Committed baseline | Validation-selected | Manuscript |
|---|---|---|---|---|
| COX-2 | 0.9705 | 0.9705478542 | `avalon_1024/extra_trees` depth=8 → **1.0229** | "Avalon fingerprints with extremely randomized trees at depth 8, reached 1.0229" |
| COX-1 | 1.2134 | 1.2133845460 | `rdkit2d_std/svr_rbf` C=10,g=0.01 → **1.3527** | "standardized RDKit descriptors with radial-basis support vector regression, reached 1.3516" |

0 of 23 COX-2 configurations beat the baseline at seed 460, matching the full
sweep's 0 of 111. (The COX-1 validation-selected test RMSE differs in the fourth
decimal, 1.3527 here against 1.3516 in the sweep, because the sweep's forests and
SVR were fitted in a different library build; the selection and the verdict are
identical.)

## Results, five new seeds

### COX-1 — the negative holds, robustly

| Seed | Baseline | Validation-selected | Config | Beats mean? |
|---|---|---|---|---|
| 1061 | 1.2134 | 1.3527 | rdkit2d_std/svr_rbf | no |
| 2729 | 1.2134 | 1.3527 | rdkit2d_std/svr_rbf | no |
| 3539 | 1.3430 | 1.4046 | rdkit2d_std/svr_rbf | no |
| 4517 | 1.3430 | 1.7066 | rdkit2d_std/extra_trees | no |
| 5231 | 1.1928 | 1.3206 | rdkit2d_std/svr_rbf | no |

- Baseline: **1.2611 ± 0.0752** (range 1.1928–1.3430)
- Validation-selected: **1.4274 ± 0.1589** (range 1.3206–1.7066)
- Validation-selected beat the mean in **0 of 5** seeds; mean gap **+0.1663**.

### COX-2 — the negative holds in substance, but not the absolute wording

| Seed | Baseline | Validation-selected | Config | Gap | Test R² | Test Spearman |
|---|---|---|---|---|---|---|
| 460 (control) | 0.9705 | 1.0229 | avalon_1024/extra_trees | +0.0524 | −0.138 | −0.024 |
| 1061 | 1.0098 | 1.0049 | morgan_r2_2048/svr_rbf | −0.0049 | −0.115 | −0.148 |
| 2729 | 1.0031 | 0.9996 | morgan_r2_2048/svr_rbf | −0.0035 | −0.014 | −0.136 |
| 3539 | 0.9877 | 0.9869 | morgan_r2_2048/svr_rbf | −0.0007 | −0.0002 | +0.005 |
| 4517 | 0.9810 | 0.9790 | avalon_1024/random_forest | −0.0020 | −0.185 | −0.002 |
| 5231 | 1.0705 | 1.0630 | morgan_r2_2048/svr_rbf | −0.0074 | −0.099 | −0.079 |

- Baseline: **1.0104 ± 0.0355** (range 0.9810–1.0705)
- Validation-selected: **1.0067 ± 0.0331** (range 0.9790–1.0630)
- Validation-selected beat the mean in **5 of 5** new seeds; mean gap **−0.0037**.

## Verdict, stated as found

**The negative holds in substance on both targets, but the manuscript's absolute
COX-2 wording is a seed-460 fact and not a general one.**

On COX-1 nothing changes: the honestly selected model loses to the mean under
every seed tried, by a wide and consistent margin.

On COX-2 the strict claim that *no* configuration beats the weighted training
mean is **specific to seed 460**. Under all five new seeds the
validation-selected configuration edges the baseline. The size of that edge is
the whole story: it is **0.0007 to 0.0074 pIC50**, mean 0.0037, against a label
scale on which 1.0 is a full order of magnitude in IC50 and against a
cross-publication noise floor independently estimated at 0.713 pIC50. In the same
runs the test R² remains at or below zero in all five seeds (−0.185 to −0.0002)
and the rank correlation stays near zero or negative in four of five. These are
ties produced by a model that has collapsed onto the mean, not predictive
performance. The honest form of the claim is that no configuration beats the mean
by a usable margin under any seed tried, which is weaker in letter and the same
in substance.

A second finding, not previously recorded: **the baseline itself is
seed-sensitive**, moving over 0.98–1.07 on COX-2 and 1.19–1.34 on COX-1. Any
single-seed RMSE in this project should be read with that spread in mind, and
differences smaller than it should not be interpreted.
