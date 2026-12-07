# Within-publication ML — COX-2, regime (3) (2026-12-06)

Question (Kevin): does any ML work *inside* an individual split — one publication's own
compound series, where the assay offset is constant by construction and cross-publication
error cannot contribute? Regimes (1) molecule-only separation (learns) and (2) publication +
whole-scaffold separation (chance) are already established; this is the untested third.

CPU only, no GPU, nothing re-embedded. Inputs are the box copies of
`outputs/sensitivity_splits.csv` and `outputs/features.npz`. New folder; no existing result
file is touched.

## Stage 1 — compounds per publication, and what qualifies

182 COX-2 publications, 1393 (compound, publication) observations,
median **5** compounds per publication, largest
**32**.

| threshold | publications |
|---|---|
| >= 15 compounds | 33 |
| >= 20 compounds | 13 |
| >= 25 compounds | 3 |
| >= 30 compounds | 2 |
| >= 40 compounds | 0 |
| >= 50 compounds | 0 |

The cliff is brutal and it is the headline of this stage: **no COX-2 publication contains more
than 32 compounds**, so the thresholds at 40 and 50 are empty and 25 and 30
are nearly so. I therefore set the useful threshold at **20** compounds rather than 25 —
at 25 only 3 publications survive, which is too few to say anything — and I say
below how that forced a change to the evaluation design.

Flat-series exclusion: pIC50 SD < 0.3 or range < 1.0 log units. Excluded on that rule:
CHEMBL4251628, CHEMBL3352402, CHEMBL4390656.

**10 publications qualify**, 6 of them with
enough distinct Murcko cores (>= 4) to support a scaffold-separated split:

| publication | compounds | Murcko scaffolds | largest core share | pIC50 SD | pIC50 range | scaffold split? |
|---|---|---|---|---|---|---|
| CHEMBL1287644 | 32 | 1 | 1.00 | 1.032 | 3.85 | NO |
| CHEMBL3407356 | 27 | 2 | 0.63 | 0.511 | 1.99 | NO |
| CHEMBL4311968 | 24 | 9 | 0.21 | 0.330 | 1.17 | yes |
| CHEMBL4765344 | 24 | 5 | 0.50 | 0.389 | 1.02 | yes |
| CHEMBL4145689 | 22 | 13 | 0.27 | 1.207 | 3.40 | yes |
| CHEMBL3808358 | 22 | 6 | 0.73 | 1.053 | 3.18 | yes |
| CHEMBL3774360 | 21 | 5 | 0.81 | 0.878 | 3.17 | yes |
| CHEMBL3351875 | 20 | 1 | 1.00 | 0.336 | 1.32 | NO |
| CHEMBL3822383 | 20 | 1 | 1.00 | 0.771 | 2.39 | NO |
| CHEMBL5032505 | 20 | 12 | 0.15 | 1.329 | 4.74 | yes |

**Design change forced by the cliff, stated plainly.** A publication of 20-32 compounds cannot
support an honest single train/validation/test partition: 60/20/20 leaves a test set of 4-6
compounds, and a Spearman over five compounds is not a result — the brief says so and I agree.
Instead each publication is evaluated by **5-fold cross-validation with pooled
out-of-fold predictions**, so the rank correlation is computed over *all* of that publication's
compounds rather than a handful, with hyperparameters chosen by an inner 3-fold on each outer
training fold only. Test compounds are never seen in selection. This is a deviation from a
single held-out split and it is the only way to get a non-trivial n at this scale.

Files: `stage1_descriptive.json`, `stage1_publication_inventory.csv`.

# Within-publication ML — COX-2, regime (3) (2026-12-06)

Question (Kevin): does any ML work *inside* an individual split — one publication's own
compound series, where the assay offset is constant by construction and cross-publication
error cannot contribute? Regimes (1) molecule-only separation (learns) and (2) publication +
whole-scaffold separation (chance) are already established; this is the untested third.

CPU only, no GPU, nothing re-embedded. Inputs are the box copies of
`outputs/sensitivity_splits.csv` and `outputs/features.npz`. New folder; no existing result
file is touched.

## Stage 1 — compounds per publication, and what qualifies

182 COX-2 publications, 1393 (compound, publication) observations,
median **5** compounds per publication, largest
**32**.

| threshold | publications |
|---|---|
| >= 15 compounds | 33 |
| >= 20 compounds | 13 |
| >= 25 compounds | 3 |
| >= 30 compounds | 2 |
| >= 40 compounds | 0 |
| >= 50 compounds | 0 |

The cliff is brutal and it is the headline of this stage: **no COX-2 publication contains more
than 32 compounds**, so the thresholds at 40 and 50 are empty and 25 and 30
are nearly so. I therefore set the useful threshold at **20** compounds rather than 25 —
at 25 only 3 publications survive, which is too few to say anything — and I say
below how that forced a change to the evaluation design.

Flat-series exclusion: pIC50 SD < 0.3 or range < 1.0 log units. Excluded on that rule:
CHEMBL4251628, CHEMBL3352402, CHEMBL4390656.

**10 publications qualify**, 6 of them with
enough distinct Murcko cores (>= 4) to support a scaffold-separated split:

| publication | compounds | Murcko scaffolds | largest core share | pIC50 SD | pIC50 range | scaffold split? |
|---|---|---|---|---|---|---|
| CHEMBL1287644 | 32 | 1 | 1.00 | 1.032 | 3.85 | NO |
| CHEMBL3407356 | 27 | 2 | 0.63 | 0.511 | 1.99 | NO |
| CHEMBL4311968 | 24 | 9 | 0.21 | 0.330 | 1.17 | yes |
| CHEMBL4765344 | 24 | 5 | 0.50 | 0.389 | 1.02 | yes |
| CHEMBL4145689 | 22 | 13 | 0.27 | 1.207 | 3.40 | yes |
| CHEMBL3808358 | 22 | 6 | 0.73 | 1.053 | 3.18 | yes |
| CHEMBL3774360 | 21 | 5 | 0.81 | 0.878 | 3.17 | yes |
| CHEMBL3351875 | 20 | 1 | 1.00 | 0.336 | 1.32 | NO |
| CHEMBL3822383 | 20 | 1 | 1.00 | 0.771 | 2.39 | NO |
| CHEMBL5032505 | 20 | 12 | 0.15 | 1.329 | 4.74 | yes |

**Design change forced by the cliff, stated plainly.** A publication of 20-32 compounds cannot
support an honest single train/validation/test partition: 60/20/20 leaves a test set of 4-6
compounds, and a Spearman over five compounds is not a result — the brief says so and I agree.
Instead each publication is evaluated by **5-fold cross-validation with pooled
out-of-fold predictions**, so the rank correlation is computed over *all* of that publication's
compounds rather than a handful, with hyperparameters chosen by an inner 3-fold on each outer
training fold only. Test compounds are never seen in selection. This is a deviation from a
single held-out split and it is the only way to get a non-trivial n at this scale.

Files: `stage1_descriptive.json`, `stage1_publication_inventory.csv`.

## Stage 2 — fits inside single publications

Grid as specified and not cut further: **Morgan r=2/2048** and **RDKit-2D standardized**
against **ridge**, **random forest** and **SVR-RBF** — 6 cells. MoLFormer was dropped
deliberately (768 dimensions against 20-32 compounds is hopeless and would only add noise),
and random forest runs a single setting (100 trees, min_samples_leaf=2, max_features=0.5)
because an inner grid over 16 training compounds selects on nothing. Ridge has 4 alphas,
SVR-RBF 4 (C, gamma) pairs, each chosen on an inner 3-fold of the outer training fold only.

Each qualifying publication is evaluated twice: **(a) random compound split** and
**(b) whole-Murcko-core separated split**, both 5-fold with pooled out-of-fold predictions,
across seeds 460, 1061, 2729, 3539, 4517, 5231, each with a scrambled-label twin
(training targets permuted inside the training fold only). 936 records.

Of the 6 publications with >= 4 distinct cores, only **3** could actually be folded by core:
CHEMBL4765344 (5 cores), CHEMBL3808358 (6) and CHEMBL3774360 (5) left at least one fold with
fewer than 2 test compounds once whole cores were kept together, so no scaffold split was
forced for them. 10 publications ran split (a), 3 ran both.

## Stage 3 — results, baselines, controls

**(a) Random compound split within the publication** — 10 publications, 360 real records.

| publication | compounds | cores | min fold test n | mean Spearman (6 cells x 6 seeds) | best cell | scrambled | % beating own-mean RMSE | median RMSE / mean-baseline RMSE |
|---|---|---|---|---|---|---|---|---|
| CHEMBL4765344 | 24 | 5 | 4 | +0.6644 | morgan/ridge +0.7218 | -0.0724 | 94% | 0.291 / 0.407 |
| CHEMBL3822383 | 20 | 1 | 4 | +0.6493 | morgan/ridge +0.7358 | -0.0600 | 83% | 0.588 / 0.775 |
| CHEMBL3407356 | 27 | 2 | 5 | +0.4551 | morgan/random_forest +0.5233 | -0.0173 | 75% | 0.459 / 0.521 |
| CHEMBL3351875 | 20 | 1 | 4 | +0.4529 | morgan/ridge +0.5896 | -0.0621 | 86% | 0.274 / 0.344 |
| CHEMBL5032505 | 20 | 12 | 4 | +0.4370 | morgan/ridge +0.6177 | -0.0448 | 83% | 1.202 / 1.381 |
| CHEMBL4311968 | 24 | 9 | 4 | +0.2154 | rdkit2d_std/random_forest +0.3346 | -0.0523 | 53% | 0.335 / 0.333 |
| CHEMBL1287644 | 32 | 1 | 6 | +0.1805 | morgan/ridge +0.5864 | +0.0413 | 47% | 1.078 / 1.047 |
| CHEMBL3808358 | 22 | 6 | 4 | +0.0255 | morgan/ridge +0.2157 | -0.1633 | 17% | 1.226 / 1.092 |
| CHEMBL4145689 | 22 | 13 | 4 | +0.0085 | rdkit2d_std/ridge +0.2365 | -0.1627 | 22% | 1.325 / 1.253 |
| CHEMBL3774360 | 21 | 5 | 4 | -0.0940 | rdkit2d_std/svr_rbf +0.0580 | -0.0999 | 17% | 0.993 / 0.897 |

Aggregate: real **+0.2995** (SD 0.3178, median
+0.3668) against scrambled **-0.0694**
(SD 0.2127); Welch t=18.303,
p=2.84e-60. Configurations beating the within-publication
training-mean RMSE: 57.8% real vs
9.7% scrambled.

**(b) Murcko-core separated split within the same publication** — 3 publications, 108 real records.

| publication | compounds | cores | min fold test n | mean Spearman | best cell | scrambled | % beating own-mean RMSE | median RMSE / mean-baseline RMSE |
|---|---|---|---|---|---|---|---|---|
| CHEMBL5032505 | 20 | 12 | 4 | +0.2476 | morgan/ridge +0.4863 | -0.1226 | 81% | 1.325 / 1.457 |
| CHEMBL4311968 | 24 | 9 | 4 | +0.1614 | rdkit2d_std/ridge +0.4172 | -0.0794 | 53% | 0.340 / 0.348 |
| CHEMBL4145689 | 22 | 13 | 3 | -0.1289 | rdkit2d_std/ridge +0.3099 | -0.0559 | 6% | 1.358 / 1.267 |

Aggregate: real **+0.0934** (SD 0.2864) against
scrambled **-0.0860**; Welch t=4.975,
p=1.37e-06. Only
46.3% of configurations beat the within-publication
mean on RMSE — worse than a coin flip, and barely above the 25.9%
the scrambled control manages.

**The contrast, on the only fair comparison.** Restricting to the three publications that ran
both split types (CHEMBL4145689, CHEMBL4311968, CHEMBL5032505): random **+0.2203** vs
core-separated **+0.0934**, Welch t=3.415,
p=7.63e-04. Same lab, same assay, same compounds, same models —
the only thing that changes is whether whole cores are held out, and the ranking signal drops by
about 60%.

**Does validation selection track test here?** Yes, and this is the opposite of the last run.
Over 312 records carrying an inner-validation score, inner Spearman
and out-of-fold Spearman correlate at **rho = +0.7767**
(random +0.7883, core-separated
+0.6972). Where real signal exists, validation finds it;
in the publication-effect run it could not, which is itself evidence there was nothing there to find.

Files: `stage23_records.csv` (936 rows), `stage23_summary.json`, `stage1_publication_inventory.csv`.

## Verdict — yes, ML works inside a single assay, and that sharpens the negative

Inside one publication's own series, with the assay offset constant by construction, models do
learn: out-of-fold Spearman averages **+0.299** against a scrambled
control of -0.069 (p=2.8e-60),
and the strongest series reach +0.65 to +0.66 (CHEMBL4765344 n=24, CHEMBL3822383 n=20) with the
best single cell at +0.74. This is the classic QSAR regime and it behaves exactly as the
literature says it should. But the moment whole Murcko cores are held out *within that same
publication* — same lab, same protocol, same day — ranking falls to
**+0.093**, and on the three publications where both splits are
possible the drop is +0.220 to +0.093
(p=7.6e-04). Assay error is entirely out of the picture in both,
so the failure mode is isolated: **it is scaffold transfer, not cross-publication noise**. That is
consistent with the docking arm's Spearman 0.373 on congeneric compounds collapsing to -0.044
across 94 publications and 223 cores, from an untrained scorer.

What this does and does not mean for the paper. It does not rescue the predictive claim and
should not be written as if it does. The paper's claim is about predicting potency for *new
chemotypes* — TCM constituents the models have never seen the core of — and this run confirms
that models cannot do that even under the most favourable conditions imaginable. What it buys is
a much stronger diagnosis: the negative is not "the data were too noisy" or "we used a hard
split", it is that these representations interpolate within a congeneric series and do not
extrapolate across cores, and we can now show both halves of that inside a single assay. Worth
one honest caveat the other way too: the core-separated number is **not** flat zero
(+0.0934 vs scrambled -0.0860,
p=1.4e-06), so there is a trace of cross-core signal —
it is just far too weak to be useful, and it does not beat the within-publication mean on error.

Limits. Ten publications is a thin base, three for the core-separated contrast, every series is
20-32 compounds, and the per-publication spread is enormous (+0.66 down to -0.09). Three
publications were excluded for a pIC50 spread too narrow to rank (CHEMBL4251628, CHEMBL3352402,
CHEMBL4390656) and no COX-2 publication has more than 32 compounds, so none of this can be made
less noisy with the data in hand. Ranking also improves more than error does: even in the random
split only 58% of configurations beat their own
publication's training mean on RMSE.


---

## Erratum, 2026-12-07

Appended 2026-12-07. Nothing above this line has been altered, and no CSV or JSON in
this directory has been modified. This note corrects the statistical treatment only;
every point estimate reported above is unchanged.

**Unit of analysis.** The Welch tests reported above were computed over records. Each
publication contributes 36 records (6 grid cells x 6 seeds) fitted to the same 20-32
compounds, so those records are replications of the analysis, not of the experiment.
The publication is the experimental unit. Treating records as independent observations
is pseudo-replication and overstates the evidence by many orders of magnitude.

Point estimates are unaffected, because every publication contributes 36 records and
therefore carries equal weight either way: the record means (+0.2995 random real,
-0.0694 its scrambled twin, +0.0934 core-separated real, -0.0860 its twin, +0.2203 the
paired random arm) are identical to the means of the per-publication means.

**Corrected tests, paired across publications (scipy.stats.ttest_rel):**

| Contrast | n publications | Means | Record-level Welch p as first reported | Corrected paired p |
|---|---|---|---|---|
| Random split real vs scrambled twin | 10 | +0.2995 vs -0.0694 | 2.84e-60 | **0.0012** (t = 4.666) |
| Random split vs core-separated, same publications | 3 | +0.2203 vs +0.0934 | 7.63e-04 | **0.084** (t = 3.219) |
| Core-separated real vs scrambled twin | 3 | +0.0934 vs -0.0860 | 1.37e-06 | **0.31** (t = 1.363) |

A Wilcoxon signed-rank test on the first contrast agrees at p = 0.0020 (W = 0.0), and
all 10 publications move in the same direction.

**What this changes in interpretation.** The first contrast survives and is the robust
result: inside a single assay these models rank compounds, significantly so over ten
publications. The second contrast, the scaffold-transfer effect, is consistent in
direction across all three publications that can be scored both ways (differences
+0.1894, +0.0540, +0.1374) but does not reach significance at n = 3; it is a
well-motivated hypothesis, not a demonstrated effect. The third contrast is
indeterminate: the core-separated arm sits above its scrambled twin on two of three
publications and below it on the third (differences +0.3702, +0.2408, -0.0730), so
whether any residual cross-core signal exists cannot be settled from these data.

**Selection note.** The three publications that could be folded on whole Murcko cores
are the most scaffold-diverse series in the set (12, 13 and 9 cores), because
foldability requires distinct cores. Eligibility for the paired contrast is therefore
a function of the variable under comparison, and their random-split mean of +0.2203
sits below the ten-publication +0.2995.

Recomputed from the per-publication table in this file and in
stage23_summary.json; independently reproduced by a round-2 review pass and by
Kevin. Figure 6 in the manuscript and its regenerating script
plot_scaffold_transfer_2026-12-07.py were updated to report the paired tests.
