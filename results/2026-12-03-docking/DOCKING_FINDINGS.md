# COX-2 docking arm - findings (2026-12-03)

Built and run entirely on the Linux box; curated data and splits read from the MSI project and copied to the box. No MSI GPU used. Every number below comes from files produced in this run (`results/`).

## Setup (unchanged from DOCKING_SETUP.md)
- Receptor: **3LN1 chain A** (celecoxib bound, 2.40 A, mouse COX-2). 5KIR was rejected: its ligand is rofecoxib, not celecoxib.
- Box: center (30.989, -22.284, -16.507), 22 A cube, from the co-crystal celecoxib centroid. Exhaustiveness 16, 9 modes, seed 42.
- Redock positive control: celecoxib best pose **0.479 A** heavy-atom RMSD to crystal (pass, < 2.0).
- AutoDock Vina 1.2.7; gnina v1.3.2 CNN rescoring of the top Vina pose on CPU (~5-9 s/pose).
- Per-ligand Vina time ranged widely (large flexible/peptidomimetic ligands took minutes at exhaustiveness 16); the 300-ligand curated run took ~12:24-15:05 PT.

## 1. Docking score vs measured potency - THE KEY TEST
Curated COX-2 compounds docked: **300**. Used for correlation: **298** (2 out-of-box positive scores excluded).
Sample spans **94 distinct publications** and **223 distinct Murcko scaffolds**, pIC50 4.00-9.70.

| Scoring function | vs measured pIC50 |
|---|---|
| -Vina score (kcal/mol) | Spearman -0.044 (p=0.45), Kendall -0.029 (p=0.46), n=298 |
| gnina Affinity (-kcal/mol) | Spearman -0.040 (p=0.49), Kendall -0.025 (p=0.52), n=298 |
| gnina CNNaffinity | Spearman +0.070 (p=0.23), Kendall +0.049 (p=0.21), n=298 |

**None of the three scores correlate with measured potency.** All Spearman/Kendall values are within noise of zero and none is significant (all p > 0.2). gnina CNNaffinity is nominally the "best" (Spearman +0.070) but is statistically indistinguishable from zero, so the honest statement is that **no scoring function won - none works** on a chemically diverse, multi-publication set.

This is the honest version of the weak 0.373 sanity-set figure from the earlier run. That 0.373 came from a single CoMFA paper (one assay, one diaryl-heterocycle chemotype), where score tracked molecular size within a congeneric series. Across 94 publications and 223 scaffolds the apparent signal disappears entirely. Plot: `docking_vs_pIC50.png`.

This agrees with the parallel ML sweep: none of 226 model configurations beat the pooled-label mean, and y-scrambling did not worsen error - there is no learnable potency signal in the pooled cross-publication labels, and docking does not recover one.

## 2. TCM constituents vs reference drugs
Ranked Vina scores (more negative = better pocket fit). Plot: `tcm_vs_reference_bar.png`.

| Compound | Group | Vina (kcal/mol) | gnina CNNaffinity |
|---|---|---|---|
| celecoxib | pharmaceutical | -12.23 | 8.07 |
| apigenin | TCM_candidate | -9.77 | 6.79 |
| baicalein | TCM_candidate | -9.71 | 5.66 |
| kaempferol | TCM_candidate | -9.66 | 7.07 |
| luteolin | TCM_candidate | -9.62 | 6.42 |
| quercetin | TCM_candidate | -9.57 | 6.54 |
| tanshinone IIA | TCM_candidate | -9.48 | 6.15 |
| cryptotanshinone | TCM_candidate | -9.17 | 6.00 |
| indomethacin | pharmaceutical | -9.06 | 6.64 |
| myricetin | TCM_candidate | -9.06 | 6.02 |
| wogonin | TCM_candidate | -8.95 | 3.96 |
| diclofenac | pharmaceutical | -8.50 | 6.24 |
| isoliquiritigenin | TCM_candidate | -8.50 | 5.87 |
| naproxen | pharmaceutical | -8.10 | 4.67 |
| berberine | TCM_candidate | -7.96 | 6.02 |
| ibuprofen | pharmaceutical | -7.74 | 5.99 |
| meloxicam | pharmaceutical | -6.85 | 4.13 |
| paeoniflorin | TCM_candidate | -6.54 | 4.90 |
| glycyrrhizin | TCM_candidate | 8.90 | 5.42 |
| albiflorin | TCM_candidate | FAILED (embed fail) | - |

**Celecoxib is the clear best (-12.23 kcal/mol; CNNaffinity 8.07)** - expected, since the receptor is its own co-crystal pocket.

**But the ranking disagrees with the project's therapeutic conclusion.** Several flavonoids - apigenin (-9.77), baicalein (-9.71), kaempferol (-9.66), luteolin (-9.62), quercetin (-9.57) - score BETTER than the small NSAIDs ibuprofen (-7.74), naproxen (-8.10), meloxicam (-6.85), and match/beat diclofenac (-8.50) and indomethacin (-9.06). gnina CNNaffinity tells the same story. Taken alone, docking would make the flavonoids look competitive COX-2 binders.

**Reconciliation - do NOT read this as the flavonoids being therapeutically relevant.** The project has no prior molecular-docking stage; its TCM conclusion rests on published human-enzyme IC50 values and pharmacokinetics (achievable plasma exposure), which show the constituents are far weaker COX-2 inhibitors than celecoxib (constituent IC50 often 100-1000x celecoxib) and sit below plausible exposure margins. The disagreement is exactly what Section 1 predicts: **a Vina score measures fit to a rigid pocket, not potency and not achievable concentration.** Flat polyphenolic flavonoids stack efficiently into the hydrophobic COX-2 channel and earn good geometric scores regardless of real-world affinity or exposure. Docking therefore does not support the flavonoids and does not contradict the project's conclusion; it illustrates why docking score cannot be used as the basis for that conclusion. The pharmacokinetics/exposure argument stands.

## 3. Docking as an extra feature (publication/scaffold split)
Tested under a **docking-restricted subset of the exact sensitivity.py publication/scaffold split** (same seed 460, same joint publication+scaffold components, same inchikey weighting and RF settings). Only docked compounds retained, so the training set is a subsample of the full 812-compound train split - this is a clearly-labelled alternative, not the full-split number.

Subset: train 175 compounds, test 88 compounds. Weighted test RMSE (lower is better):

| Model | Weighted test RMSE | Beats subset mean? |
|---|---|---|
| Weighted training mean (subset baseline) | 0.892 | - |
| Morgan only | 0.978 | False |
| Morgan + Vina + CNNaffinity | 0.964 | False |
| Docking features only | 0.948 | False |

**Docking adds nothing.** No model beats the subset weighted-mean baseline (0.892); adding docking features to Morgan changes test RMSE only marginally and still loses to the mean. For reference the full-split baseline the project reports is COX-2 0.9705 / COX-1 1.2134 (not directly comparable to this subsampled baseline). Consistent with the sweep: no learnable signal to add to.

## 4. Failures and out-of-box ligands
- **Embedding failure (1):** `albiflorin` (seed, TCM) - RDKit could not generate a 3D conformer even with a robust ETKDGv3 + random-coords retry; it is a bridged bicyclic monoterpene glucoside whose cage/stereochemistry defeats distance-geometry embedding. Not docked.
- **Out-of-box positive scores (3 total) - these are box/size failures, NOT predictions of "no binding":**
  - `glycyrrhizin` (seed, TCM): +8.905 kcal/mol - a large triterpenoid saponin that does not fit the 22 A box.
  - curated `HDWYAPCZHCDUNP-JVZQWSIASA-N`: +9.525 kcal/mol - triterpenoid, too large for the box.
  - curated `SLRUKOOLECYYPS-SUOUTXFWSA-N`: +2.027 kcal/mol - likewise does not fit.
  These are excluded from correlations and the ranking chart; a positive Vina energy here means the optimizer could not place the ligand in the box, not that the compound is a true non-binder. 3 ligands affected.
- All other 300 curated and 18 other seed ligands docked successfully.

## 5. Files (box: /workspace/docking-arm/results/, mirrored to /workspace/docking-out/)
- `curated_scores.csv` - Vina + gnina scores for all 300 curated ligands
- `seed_scores.csv` - 20 seed ligands (14 TCM + 6 reference)
- `curated_merged.csv` - scores joined to measured pIC50, scaffold, publications, split
- `curated_sample_meta.csv` - the sampled compounds and how they were drawn
- `results.json` - all numbers above
- `docking_vs_pIC50.png`, `tcm_vs_reference_bar.png`
- `albiflorin_reembed.csv` - robust re-embed attempt (failed)
- `DOCKING_SETUP.md` - install/receptor/box/redock details
