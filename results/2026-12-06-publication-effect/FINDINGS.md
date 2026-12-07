# Publication-effect diagnostic — COX-2 (2026-12-06)

Question: under a publication-separated split the model must predict another lab's assay
offset from structure. Does chemistry signal survive when that offset is **removed**
(each compound's deviation from its own publication's mean) rather than predicted?
Primary metric: **within-publication Spearman**, not pooled RMSE. CPU only, COX-2 only.

Run started 2026-12-06 18:00:41 local. Inputs read-only; nothing outside this folder written.

## Stage 1 — descriptive, no models

| quantity | value |
|---|---|
| COX-2 rows in `outputs/sensitivity_splits.csv` | 1400 |
| unique compounds | 1360 |
| publications | 182 |
| (compound, publication) observations | 1393 |
| singleton publications dropped | 30 (removing 30 observations) |
| publications retained | 152 |
| observations retained | 1363 across 1336 compounds |
| publications with >= 4 compounds | 114 (1267 observations) |

Singletons are dropped because a lone compound in a publication has a deviation of exactly
zero by construction: it carries no information about within-publication ordering and would
inflate any pooled statistic with structural zeros.

**Variance after centering.** Raw per-observation pIC50 SD 0.9962.
Centered target SD 0.6286 (naive, ddof=1) /
**0.6667** after charging one degree of freedom per
publication for the mean that was removed. That is
44.8% of the raw variance retained, and
0.935x the measured cross-publication noise floor of
0.7127 pIC50 (training-mean baseline 0.9705).

Reading: centering does **not** collapse the target — most of the spread is within
publications, not between them. So there is something left to predict, and the
offset-removal hypothesis is testable rather than vacuous. Note the floor of 0.7127
was measured *across* publications, so it is an upper bound on the noise in this
within-publication target rather than a like-for-like comparison.

Files: `stage1_descriptive.json`, `centered_target_cox2.csv`.

## Stage 2 — representations and models chosen, and why

Three representations spanning the space, not twelve: **Morgan r=2, 2048 bits** (substructure
presence, the field's default baseline), **RDKit 2D standardized** (~200 interpretable physico-
chemical descriptors, a different inductive bias entirely), and **frozen MoLFormer-XL**
(768-d pretrained chemical-language embedding, `ibm-research/MoLFormer-XL-both-10pct`, reused
from `outputs/features.npz` so no model is run here). Four model families: **ridge** (linear
control), **random forest** and **hist gradient boosting** (two different non-linear tree
regimes), **SVR-RBF** (kernel). 12 pairings, not 144.

**What I cut and why:** the other nine representations (MACCS, Avalon, counts, concatenations,
etc.) and nine model families from the full sweep. The established result is that 111 pairings
all land in the same place, so the marginal pairing carries no information about the
hypothesis under test; the question here is whether a *different target definition* changes
anything, and three well-separated representations answer that inside the compute budget.

Leakage discipline unchanged: the split still separates publications **and** Murcko scaffolds
(the seed-independent `component` column, a union-find over both), hyperparameters are selected
on validation only, 1/count sample weighting where the estimator supports it.

Selection criterion is validation within-publication Spearman, matching the primary metric.

## Stage 3 — within-publication Spearman, seed 460

| representation | model | hyperparam | val Spearman | **test Spearman (n-wtd)** | test (unwtd) | pubs | compounds |
|---|---|---|---|---|---|---|---|
| morgan | svr_rbf | C=1,g=0.01 | +0.1650 | +0.0043 | -0.0385 | 17 | 197 |
| morgan | hist_gbr | lr=0.1,leaves=15 | +0.1535 | +0.0167 | +0.0536 | 22 | 259 |
| rdkit2d_std | hist_gbr | lr=0.1,leaves=15 | +0.1484 | +0.0699 | +0.0731 | 22 | 259 |
| rdkit2d_std | ridge | alpha=100 | +0.1290 | +0.1103 | +0.0949 | 22 | 259 |
| morgan | random_forest | depth=8 | +0.0830 | +0.0225 | +0.0314 | 22 | 259 |
| rdkit2d_std | random_forest | depth=8 | +0.0799 | +0.0928 | +0.0894 | 22 | 259 |
| rdkit2d_std | svr_rbf | C=10,g=scale | +0.0758 | +0.1858 | +0.1137 | 22 | 259 |
| molformer | ridge | alpha=1 | +0.0541 | -0.0330 | -0.1619 | 22 | 259 |
| morgan | ridge | alpha=1000 | +0.0168 | +0.0935 | +0.0109 | 22 | 259 |
| molformer | random_forest | depth=None | +0.0154 | +0.2240 | +0.2240 | 22 | 259 |
| molformer | svr_rbf | C=10,g=scale | +0.0125 | +0.0718 | -0.0502 | 22 | 259 |
| molformer | hist_gbr | lr=0.1,leaves=15 | -0.0070 | +0.1223 | +0.0695 | 22 | 259 |

Publications with fewer than 4 test compounds are excluded: a rank correlation over
three points takes only a handful of discrete values and is noise. Surviving publications are
aggregated weighted by compound count, with the unweighted mean reported alongside so one
large publication cannot carry the number.

Headline configuration by validation: **morgan / svr_rbf
(C=1,g=0.01)**, test n-weighted Spearman **+0.0043**
over 17 publications / 197 compounds.

Per publication:

| publication | test compounds | Spearman |
|---|---|---|
| CHEMBL4311968 | 24 | +0.2376 |
| CHEMBL4765344 | 24 | +0.0844 |
| CHEMBL3352402 | 22 | -0.3047 |
| CHEMBL4261574 | 18 | -0.1269 |
| CHEMBL3745634 | 17 | +0.4278 |
| CHEMBL4393660 | 14 | -0.0681 |
| CHEMBL4373665 | 14 | +0.0154 |
| CHEMBL2157877 | 11 | -0.4771 |
| CHEMBL1135906 | 10 | +0.5754 |
| CHEMBL1629710 | 9 | +0.0833 |
| CHEMBL4706621 | 6 | +0.0857 |
| CHEMBL1221239 | 6 | -0.6571 |
| CHEMBL3351295 | 5 | -0.2236 |
| CHEMBL4422618 | 5 | +0.1000 |
| CHEMBL5543066 | 4 | -0.2582 |
| CHEMBL4130432 | 4 | -0.9487 |
| CHEMBL4364303 | 4 | +0.8000 |

Files: `stage23_grid_seed460.json`, `stage23_grid_seed460.csv`,
`stage3_headline_per_publication_seed460.json`.

## Stage 4 — scrambled-label control on the centered target

Training-set centered targets permuted among training rows (validation and test untouched,
selection re-run on each scrambled fit), 5 replicates, headline configuration
morgan/svr_rbf.

Real test within-publication Spearman **+0.0043**.
Scrambled: -0.0169, +0.0250, +0.0210, -0.0612, -0.1125 — mean
**-0.0289**, SD 0.0582.

If the real number is not clearly outside this scrambled spread, the centered target shows no
signal the control cannot produce by chance, and any positive value is an artifact of the
metric rather than chemistry.

File: `stage4_scramble_control.json`.

## Stage 5 — seed repeat of the headline configuration

Seeds 460 (primary, the committed partition's seed) plus [1061, 2729, 3539, 4517, 5231].
Forbidden seeds [20000, 70000, 75000, 80000, 85000] avoided; no V2-22, no 80000/85000 splits.

| seed | role | hyperparam | val Spearman | test Spearman (n-wtd) | pubs | compounds |
|---|---|---|---|---|---|---|
| 460 | primary | C=1,g=0.01 | +0.1650 | +0.0043 | 17 | 197 |
| 1061 | repeat | C=1,g=scale | +0.1066 | +0.1377 | 22 | 253 |
| 2729 | repeat | C=1,g=0.01 | +0.1337 | -0.1801 | 13 | 143 |
| 3539 | repeat | C=10,g=0.01 | +0.1039 | +0.1303 | 17 | 200 |
| 4517 | repeat | C=10,g=0.01 | +0.1657 | -0.0082 | 14 | 166 |
| 5231 | repeat | C=1,g=scale | +0.1121 | +0.1258 | 22 | 253 |

Across 6 seeds: mean **+0.0350**, SD 0.1241,
positive in 4 of 6.
Scrambled control mean for comparison: -0.0289 (SD 0.0582).

File: `stage5_seed_repeat.json`, `stage5_seed_repeat.csv`.

## Verdict — chemistry signal does NOT survive offset removal

Removing the publication offset was worth testing and the data supported testing it: centering
left 0.6667 pIC50 of within-publication spread (df-corrected), 45% of the raw variance and
0.94x the 0.7127 cross-publication noise floor, over 152 publications and 1,363
compound-publication observations. So the target was not hollowed out by centering. But the
answer is a null. At seed 460 the configuration chosen on validation (Morgan / SVR-RBF,
C=1 gamma=0.01) scored a within-publication test Spearman of **+0.0043** — nothing. Across the
five repeat seeds the same configuration gave +0.1377, -0.1801, +0.1303, -0.0082, +0.1258,
mean over all six seeds **+0.0350** (SD 0.1241), sign flipping
three times. The scrambled-label control gave -0.0289 (SD 0.0582),
and a Welch test of the six real seeds against the five scrambles returns
t=1.122, p=0.2973: the real
runs are statistically indistinguishable from runs trained on permuted labels. The per-publication
breakdown says the same thing — 9 of 17 scored publications positive, values running from
-0.6571 to +0.5754, which is what noise over 6-24 compounds looks like.

The sharpest evidence that the spread across the grid is noise rather than a model-choice effect:
across the 12 representation-model pairings, validation Spearman and test Spearman correlate at
rho = **-0.5385**. Selection on validation picked the pairing that did *worst* on test. The
eye-catching numbers in the Stage 3 table (MoLFormer/random forest +0.2240, RDKit-2D/SVR +0.1858)
are not findings; they are what you get by reading the test column of a 12-cell table, and they
cannot be reached by any honest selection rule. Reporting one of them would be the hunt for a
better-looking framing that this experiment was designed to avoid.

Interpretation. The hypothesis was that the publication-separated split forces the model to
predict another lab's assay offset, and that chemistry signal would reappear once the offset was
removed. The offset is real and large — it accounts for 55% of the pooled variance (ICC 0.55) —
but removing it does not uncover anything underneath. Within a single publication, across
compounds the model has never seen and whose scaffolds are held out, ranking is at chance. That
makes the original negative stronger rather than weaker: the failure is not an artifact of asking
the models to predict a between-laboratory constant, because they also fail on the part of the
target where that constant is gone. COX-1 was not run; the rule was to run it only if COX-2 showed
something, and COX-2 did not. COX-1 also has zero repeated compounds, so it has no measurable
noise floor to compare against.

Limits worth stating. A within-publication Spearman over a median of 6 compounds is a coarse
instrument, and the metric could only be scored on 17-22 of the 152 publications because the rest
fall in train or validation or are too small. A negative here rules out a strong effect, not a
weak one. The centering uses each publication's own mean, including its test compounds, which is
harmless for a rank metric (any per-publication constant leaves ranks unchanged) but means the
centered *RMSE* numbers in the JSON are not a clean held-out quantity and should not be quoted.

Files: `verdict_stats.json`, plus the stage files above.

