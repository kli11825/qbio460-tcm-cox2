# QBIO460: TCM constituents and COX-2 potency prediction (results and code)

Kevin Li, Andy Wu, and Mahtab Chowdhury, USC QBIO 460. This repository holds the results, figures, code and public-source data tables behind our final report on whether machine-learning models can predict COX-1/COX-2 inhibitory potency (IC50) for traditional-Chinese-medicine constituents using published ChEMBL data.

## What we found (and did not find)

**Central result: negative.** Pooled, heterogeneous published COX IC50 data cannot support a predictive potency model once the train/test split controls for leakage (publication- and scaffold-separated partitions). On the primary split (greedy allocation, seed 460), no COX-2 configuration out of 111 beat the weighted training-mean baseline (RMSE 0.9705 pIC50); the validation-selected model (Avalon fingerprints with extremely randomized trees) reached 1.0229. That strict wording is specific to seed 460: in a five-seed repeat of the split allocation the validation-selected COX-2 configuration edged the baseline in all five new seeds, but only by 0.0007 to 0.0074 pIC50 (test R^2 at or below zero in every seed), which is a tie with the mean, not predictive performance. On COX-1 the selected model lost to the mean in all five seeds. See `results/2026-12-06-seed-repeat/FINDINGS.md`.

Two follow-up diagnostics sharpen, rather than reverse, that conclusion:

- **Within-publication result (a contrast that sharpens the negative result).** Inside single COX-2 publications, with compounds assigned to folds at random, the models do rank compounds: mean out-of-fold Spearman +0.2995 for the real labels against -0.0694 for scrambled labels over 10 qualifying publications (paired publication-level p = 0.0012). The pooled, cross-publication design is where prediction fails. See `results/2026-12-06-within-publication/FINDINGS.md`.
- **Scaffold-transfer contrast: suggestive and underpowered, not a positive result.** For the three publications that can be scored both ways, mean Spearman is +0.2203 under a random compound split and +0.0934 when whole Murcko cores are held out. The direction is the same in all three, but the paired publication-level test gives p = 0.084, which does not reach significance. Core-separated real labels against their scrambled twin gives p = 0.31 (indeterminate). Those three publications are also the most scaffold-diverse in the set, so eligibility depends on the variable being compared.
- **Docking found no relationship** between docking score and measured potency across 298 curated COX-2 compounds.
- **Label-noise floor.** The pooled within-compound SD across publications for COX-2 is 0.7127 pIC50, estimated from only 18 compounds measured in more than one publication, against the 0.9705 baseline. Cross-publication disagreement is therefore a large part of the story but does not by itself account for the whole baseline.

`results/2026-12-06-within-publication/FINDINGS.md` contains a dated 2026-12-07 erratum. The original within-publication tests were pseudo-replicated across records; they were redone as paired publication-level tests. The erratum is kept on purpose.

This is a study of data limitations. It does not show that any herb or constituent works or does not work against COX-2, and nothing here is a clinical or dosing claim.

## The paper

`paper/` holds two versions of the same report. The condensed version is the one submitted for the course. The full-length version carries identical content at greater length and is kept here so the full argument remains available.

- **Submitted (condensed):** 32 pages, 11,325 words, 11 figures, 3 tables, 20 references. These files use a `_condensed` suffix.
- **Full-length:** 36 pages, 12,213 words, the same 11 figures, 3 tables and 20 references. These keep the original filenames.

The two versions state the same claims and the same numbers: all 340 distinct numeric values appear in both, none were lost and none were added, and all 30 named caveats remain. Appendix B is byte-identical between them. The reduction is prose only (12,213 to 11,325 words; 36 to 32 pages).

SHA-256, condensed (submitted):

- `paper/paper_manuscript_condensed.md`: `51e1a1a23c9534848291d468d1363bc874ace515f1766f5426e6bfa0b2a41561`
- `paper/QBIO460_TCM_COX2_Final_Report_condensed.pdf`: `e9786feb0a57a090ada81ebc4e12b4ac5c7fd45ced448b7e439f2d03ea13b44c`
- `paper/QBIO460_TCM_COX2_Final_Report_condensed.docx`: `e3dc90c7af5c5b9cdf279e8fde7fb008f9cacfaafb208b2b2fa2e280dbb97b24`

SHA-256, full-length:

- `paper/paper_manuscript.md`: `bd27ebed1d005e497ba8acced403aad1e409bedf95e5b66040793b613a715609`
- `paper/QBIO460_TCM_COX2_Final_Report.pdf`: `77a9d1ee273a10dd0b8d73caa29cd39b1e8cd612131d97ac4e1955390074058e`
- `paper/QBIO460_TCM_COX2_Final_Report.docx`: `4ef66ab0888f4c21f147ee6f76f84eac8e47a0a2d4f65954e6276b3fdd66e07c`

Each version is accompanied by its build manifest and verification file (`paper_build_manifest.json` and `verification.json` for the full-length report; the same names with a `_condensed` suffix for the submitted report). Appendix B of the paper reports a separate methods pilot; its code, data and results are not part of this repository.

## Folder map

```
README.md
.gitignore
data/        compound_structures.csv, assay_compound_labels.csv, sensitivity_splits.csv, chembl_status.json, NOTICE.md
results/     one folder per analysis, each with its own FINDINGS.md / summary JSON / CSV
  2026-12-03-ml-sweep/           the 111-configuration sweep (results.json, FINDINGS.md, plot)
  2026-12-03-docking/            docking arm: scores, merged tables, DOCKING_SETUP.md, DOCKING_FINDINGS.md
  2026-12-06-seed-repeat/        five-seed repeat of the split allocation
  2026-12-06-label-noise-floor/  cross-publication label-noise estimate
  2026-12-06-publication-effect/ publication-centred target diagnostic
  2026-12-06-within-publication/ within-publication CV, scrambled twins, scaffold-transfer contrast (+ 2026-12-07 erratum)
  2026-12-06-figure5-replot/     corrected replot of the docking figure (Figure 5)
  2026-11-23-consolidated/       earlier consolidated analysis (experimental measurements, exposure calculations, notebook)
paper/        full-length report (original filenames) and condensed submitted report (*_condensed)
figures/     figure images as embedded in the final report (10 of the paper's 11 figures; Figure 11 belongs to the Appendix B pilot and appears only inside the paper)
code/        analysis, sweep and plotting scripts (incl. build_project_paper.py), requirements.txt, requirements-resolved.txt
```

## How to reproduce

Honest status: the scripts were written and run inside the original project folder (an `outputs/` and `data/` layout at the project root, Python 3.12, Windows). They have **not** been re-run from this repository layout. Some scripts contain a `<PROJECT_ROOT>` placeholder where the original absolute project path was; set it to your project root (`code/sweep_mlsweep_2026-12-03.py`, `code/build_findings_mlsweep.py`, `code/run_sweep_mlsweep.ps1`) and the result-folder scripts read `outputs/sensitivity_splits.csv` and `outputs/features.npz` relative to the project root. To re-run, recreate that layout (place `data/*.csv` under `outputs/`) or edit the paths.

1. Create a Python 3.12 environment and install `code/requirements.txt` (tested versions are in `code/requirements-resolved.txt`).
2. `code/setup_model.py` downloads the pinned MoLFormer inference weights; `code/features.py` then builds the fingerprint and embedding features. The feature file (`features.npz`) is not included.
3. The split allocation is in `data/sensitivity_splits.csv` (label-blind greedy allocation at seed 460, fixed before any model was scored). The sweep is `code/sweep_mlsweep_2026-12-03.py`; each later analysis has its script inside its own results folder.
4. `code/plot_scaffold_transfer_2026-12-07.py` regenerates the scaffold-transfer figure from the frozen summary alone (`results/2026-12-06-within-publication/stage23_summary.json`).
5. The docking arm was executed on a separate Linux machine because one of the two docking programs has no Windows build. `results/2026-12-03-docking/DOCKING_SETUP.md` lists versions and preparation steps. No docking driver script is included in this repository.

Do not re-run any figure-building script that copies a historical docking image over `figures/docking_vs_pIC50.png`: Figure 5 was corrected by `results/2026-12-06-figure5-replot/`.

## Data and attribution

The tables in `data/` are derived from ChEMBL (release ChEMBL_37, 2026-05-01, recorded in `data/chembl_status.json`; source: https://www.ebi.ac.uk/chembl/). ChEMBL IDs are preserved. Structure standardization (RDKit cleanup, fragment-parent, uncharger) and the within-assay aggregation rules are described in `data/NOTICE.md` and in the paper. Please cite ChEMBL: Mendez D, et al. ChEMBL: towards direct deposition of bioassay data. Nucleic Acids Res. 2019;47(D1):D930-D940. doi:10.1093/nar/gky1075. ChEMBL data is distributed by its authors under CC BY-SA 3.0; see `data/NOTICE.md`.

## What is and is not included

Included: the results folders listed above, the figures, the analysis and plotting code, and three ChEMBL-derived data tables.

Not included: the raw ChEMBL API cache, embedding and feature files, model weights, per-record activity evidence tables, herb-to-constituent evidence tables and per-compound predictions for the project's candidate TCM compounds, the course slide deck, and the reading library. Hypothesis-generating predictions for candidate compounds are not provided here and should not be read as experimental results.

## Limits worth knowing

- The ChEMBL activity sample is bounded and not an unbiased sample of all COX literature.
- Several published values are measured in different assays and species contexts; the study keeps assay rows separate and never aggregates across assays.
- Within-publication analyses cover only 10 publications (3 for the scaffold-transfer contrast).
- Historical result files are preserved as run. Corrections appear as dated errata or new folders, not rewrites.

## License

No license has been chosen for the code or results yet.


