# Cross-publication label-noise floor — pooled COX IC50 data (QBIO460)

Run date: 2026-12-06, America/Los_Angeles. Script: `label_noise_floor_2026-12-06.py`.
Input (read-only): `outputs/sensitivity_splits.csv`; baselines read from
`outputs/sensitivity_metrics.json`. Results: `out/label_noise_floor.json`.
Nothing existing was modified.

## The question

Is the weighted-training-mean baseline (COX-2 0.9705, COX-1 1.2134 pIC50) simply
the irreducible measurement-noise floor of the pooled labels? If the same
compound measured in two different publications disagrees by about one pIC50
unit, then no model could ever beat the mean, and the project's negative result
would be a restatement of assay heterogeneity rather than a finding about
chemistry, molecular representations or model families.

## Direct answer

**No — but it is closer than it looks, and the answer differs by target.**

### COX-2 — estimated

| Quantity | Value |
|---|---|
| Rows / unique compounds / publications | 1,400 / 1,360 / 182 |
| Compounds measured in more than one publication | **18** (1.3% of compounds) |
| Publication-level observations for those 18 | 51 (33 degrees of freedom) |
| **Pooled within-compound SD across publications** | **0.7127** |
| Median per-compound SD | 0.4212 |
| Mean per-compound SD | 0.5533 |
| Median per-compound range | 0.8177 |
| Max per-compound range | 3.1280 |
| Test-partition label SD | 0.9574 |
| Weighted-training-mean baseline | 0.9705 |
| Baseline / pooled noise SD | **1.362** |
| Structure-attributable SD, if noise is the pooled value | 0.6393 |

The pooled within-compound SD is the proper estimator of measurement noise
(sum of squares within compounds over within-compound degrees of freedom). It is
**0.713 pIC50**, against a baseline of **0.9705**. So cross-publication
disagreement accounts for a large share of the baseline but not all of it: a
perfect model would still be floored at roughly 0.713 rather than at zero, and
the headroom between 0.713 and 0.9705 is real. None of the 226 sweep
configurations came anywhere near closing it; the best honest COX-2 result was
1.0229, which is worse than the mean, not merely short of the floor.

### COX-1 — could not be estimated

**Zero** of the 179 COX-1 compounds are measured in more than one publication, so
the cross-publication noise floor cannot be estimated for COX-1 from these data
at all. This is a genuine gap, not a small number: no replication exists to
measure. Any statement about the COX-1 noise floor would be unsupported.

## Caveat that must travel with the number

The COX-2 estimate rests on **18 compounds and 33 degrees of freedom**, 1.3% of
the target's compounds. It is indicative, not decisive. Compounds that happen to
be re-measured across publications may also be unrepresentative of the full set —
re-measurement tends to favour well-known reference compounds, which may be
measured more carefully, or contested compounds, which may be measured more
variably. The direction of that bias is unknown.

## Correction to an earlier scratch estimate

An earlier scratch diagnostic (not saved as a project result) reported the noise
floor as "0.42-0.55". Those were the **median and mean of per-compound SDs**, and
both are reproduced here (0.4212 and 0.5533). They are the wrong estimator for
this question, because they weight a compound measured twice equally with one
measured five times and they ignore within-compound degrees of freedom. The
pooled estimator, **0.7127**, supersedes them. The qualitative conclusion is
unchanged in direction but materially weaker in degree: the gap between the
noise floor and the baseline is 1.36-fold, not the roughly 2-fold the scratch
numbers implied.
