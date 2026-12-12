# QBIO460: TCM constituents and COX-2 potency prediction

Kevin Li, Andy Wu, and Mahtab Chowdhury, USC QBIO 460. This repository holds the results, figures, code and public-source data tables behind our final report on whether machine-learning models can predict COX-1/COX-2 inhibitory potency (IC50) for traditional-Chinese-medicine (TCM) constituents from published ChEMBL data.

**Start here**

- The submitted paper: [paper/QBIO460_TCM_COX2_Final_Report_short_revised.pdf](paper/QBIO460_TCM_COX2_Final_Report_short_revised.pdf) (Word copy: [.docx](paper/QBIO460_TCM_COX2_Final_Report_short_revised.docx); Markdown source: [paper_manuscript_short_revised.md](paper/paper_manuscript_short_revised.md)). The exact snapshot submitted for grading is the git tag **`apollo`** (commit `b13b5a1`). This README was reorganised after submission and does not change any file in that snapshot.
- The headline numbers: [Table 1 source](results/2026-12-11-bootstrap-ci-group/FINDINGS.md) and the [111-configuration sweep](results/2026-12-03-ml-sweep/FINDINGS.md).
- A map of every results folder: [Results map](#results-map). How the folders relate to the paper: [Folder layout](#folder-layout).

## What the project asked

Two questions, on pooled published COX-1/COX-2 IC50 data from ChEMBL:

1. Can a model trained on published COX assays predict the potency of compounds from unfamiliar publications and chemical scaffolds, and does a pretrained molecular representation (MoLFormer) help compared with a fingerprint (Morgan)?
2. What do the measurements in the literature, taken assay by assay, say about the potency of selected TCM constituents (five herbs, 14 candidate constituents) against human COX-2, and is there human exposure data that would make that potency plausible in vivo?

## Headline finding (negative)

On the primary split (joint publication and Murcko-scaffold separation, label-blind greedy 60/20/20 allocation, seed 460), **none of the 111 COX-2 representation-by-learner configurations beat the weighted training-mean baseline** (weighted test RMSE 0.9705 pIC50). Ten configurations equalled it exactly, and each of those did so by regularizing away every coefficient, which means they predicted the training mean. The validation-selected model (Avalon fingerprints with extremely randomized trees) reached 1.0229. COX-1 is a secondary, small-sample check (36 test compounds in four connected groups): five of 111 configurations scored below the COX-1 baseline of 1.2134 only when ranked on the test set, and the bootstrap covers only the best of them, which was selected on that same test set, so that result is inconclusive.

Supporting results, each in its own folder (see the map below):

- **Bootstrap intervals (Table 1 of the paper).** Resampling connected publication-scaffold groups, the COX-2 validation-selected model's gap to the baseline is +0.052 with 95% CI [-0.005, +0.116]; the Morgan and MoLFormer forests are +0.070 [+0.003, +0.131] and +0.038 [+0.001, +0.066]. Row-level resampling gives narrower intervals, which are anti-conservative because the split allocates whole groups.
- **Five-seed repeat.** On five further split seeds the validation-selected COX-2 model edged the mean by at most 0.0074 pIC50, with test R^2 at or below zero every time: a tie with the mean, not predictive performance.
- **Within publications the models do rank compounds.** With compounds assigned to folds at random inside single publications, mean out-of-fold Spearman is +0.2995 for real labels versus -0.0694 for scrambled labels over 10 qualifying publications (paired publication-level p = 0.0012). The scaffold-held-out contrast on the three publications that can be scored both ways (+0.2203 random, +0.0934 core-held-out) is suggestive and underpowered (p = 0.084). Pooled, cross-publication prediction is where it fails.
- **Docking found no relationship** between docking score and measured potency across 298 curated COX-2 compounds (Vina Spearman -0.044).
- **Cross-publication disagreement.** The pooled within-compound SD across publications is 0.7127 pIC50, estimated from only 18 repeated compounds. We use it as indicative context for the scale of disagreement, not as a hard floor on achievable error, and draw no conclusion about headroom from it.

This is a study of data limitations. It does not show that any herb or constituent works or does not work against COX-2, and nothing here is a clinical or dosing claim.

## Paper

[`paper/`](paper/) holds three versions of the report. All three are kept so nothing is lost; the short revised report is the one that was submitted.

| Version | Files | Notes |
|---|---|---|
| **Submitted (short, revised)** | `QBIO460_TCM_COX2_Final_Report_short_revised.pdf` / `.docx`, `paper_manuscript_short_revised.md` | Snapshot at tag `apollo`. 12 pages, 6 figures. |
| Condensed full-length | `QBIO460_TCM_COX2_Final_Report_condensed.*`, `paper_manuscript_condensed.md` | 32 pages, 11 figures; includes Appendix B (a separate methods pilot). |
| Full-length | `QBIO460_TCM_COX2_Final_Report.*`, `paper_manuscript.md` | 36 pages; same content as the condensed version at greater length. |

Each version has a build manifest and verification file (`paper_build_manifest*.json`, `verification*.json`). SHA-256 of the submitted files:

- `paper/paper_manuscript_short_revised.md`: `b4e7662642fd2937bb16bc426fbd64248cca77e54f95543e60f4c980d3de2c7a`
- `paper/QBIO460_TCM_COX2_Final_Report_short_revised.pdf`: `161e6f03f60106882fbc87586a4e7165c2cfe04077af2208c561530bd4f72f93`
- `paper/QBIO460_TCM_COX2_Final_Report_short_revised.docx`: `47bc7016d8595e86bb057f3efbbd8f9219697a0d4412c2c47ececa85bb57ed2c`

SHA-256 of the full-length and condensed versions (regenerated 2026-12-11 to align their claims with the submitted paper; the longer structure, 11 figures, and Appendix B are retained):

- `paper_manuscript_condensed.md` `194aea71fb90e5cd8b3feb6f23c558d9002701deb2d99b5f395ca0c582df55c6`; PDF `7757909fd7eaff490d38e18386d63c4b0d4fef4b83c32211c256ce4bc6c64eef`; DOCX `e8e3bfa4b8e7d47eec0c744b1a95194ecc994a4f424e2bb32908a6cc944231c6`
- `paper_manuscript.md` `f4db934a1d5ae232579bdc5a2b3bd8587242d12f197df4fefcf993e31ccd1528`; PDF `b11502bb067ca16659619b459d10976f7651ba3267cab922306cd1c5055f0e67`; DOCX `d00cc648d2c83b2c16e2a27e31840fefccb914b261562f73b8992d84a1f7a9b2`

## Results map

One folder per analysis under `results/`, named by date. Historical result files are append-only: corrections appear as dated errata or new folders, never as rewrites.

| Folder | What it contains | What was concluded |
|---|---|---|
| [`2026-11-23-consolidated`](results/2026-11-23-consolidated/) | The earlier consolidated analysis: FINDINGS and CHANGELOG, experimental measurements, within-assay ratios, exposure calculations and records, source registry, audit and verification files, notebook and HTML export, figures. | Some purified constituents inhibit human COX-2 in vitro but are less potent than celecoxib in the same assays; the available human plasma exposure examples are below nominal in-vitro IC50 values; models did not beat a training-mean baseline under publication/scaffold separation. |
| [`2026-12-03-ml-sweep`](results/2026-12-03-ml-sweep/) | `results.json` (regression, classification, y-scrambling, applicability-domain results), `FINDINGS.md` (with a dated 2026-12-11 erratum on the grid wording), plot. | 111 fitted configurations per target (12 representations crossed with 12 learner settings; 144 grid cells, 111 run), plus two baselines per target: 0 of 111 beat the COX-2 baseline; 5 of 111 beat COX-1 only when ranked on the test set. |
| [`2026-12-03-docking`](results/2026-12-03-docking/) | Docking setup and findings, per-compound scores, merged tables, plots, `results.json`. | No docking score correlates with measured potency across 298 curated COX-2 compounds. The docking driver script is not included. |
| [`2026-12-06-seed-repeat`](results/2026-12-06-seed-repeat/) | Script, per-seed results (CSV/JSON), summary tables, FINDINGS. | Five new split seeds: the validation-selected COX-2 model ties with the mean (at most 0.0074 pIC50 better, R^2 at or below zero). COX-1 selected model lost to the mean in all five. |
| [`2026-12-06-label-noise-floor`](results/2026-12-06-label-noise-floor/) | Script, `label_noise_floor.json`, FINDINGS. | Pooled within-compound cross-publication SD 0.7127 pIC50 from 18 repeated COX-2 compounds; indicative context only. COX-1 lacked enough repeats. |
| [`2026-12-06-publication-effect`](results/2026-12-06-publication-effect/) | Publication-centred target diagnostic: staged JSON/CSV outputs, scramble control, seed repeat, run log and manifest, FINDINGS. | Centering labels within publications removes a large share of variance, yet the within-publication ranking signal on strict splits is not distinguishable from scrambled labels. |
| [`2026-12-06-within-publication`](results/2026-12-06-within-publication/) | Within-publication cross-validation, scrambled twins, scaffold-transfer contrast, publication inventory, plot, FINDINGS with a dated 2026-12-07 erratum. | Models rank compounds inside single publications; the scaffold-transfer drop is suggestive and underpowered (3 publications). The erratum records that the original tests were pseudo-replicated and were redone at publication level. |
| [`2026-12-06-figure5-replot`](results/2026-12-06-figure5-replot/) | Script and corrected docking-score figure (Figure 5 in the longer reports). | Replot only; supersedes an earlier docking figure. |
| [`2026-12-11-bootstrap-ci`](results/2026-12-11-bootstrap-ci/) | **Supplement: row-level** paired bootstrap results for all six Table 1 comparisons (script, JSON, FINDINGS), with intervals and draw percentages. | Row-level intervals sit above zero for the five model-versus-baseline comparisons other than the test-selected COX-1 configuration, but row-level resampling is anti-conservative for this split. |
| [`2026-12-11-bootstrap-ci-group`](results/2026-12-11-bootstrap-ci-group/) | **Source of Table 1: group-level** paired bootstrap (resampling connected publication-scaffold groups: 21 COX-2, 4 COX-1). Script, JSON, FINDINGS. | COX-2 validation-selected interval straddles zero; the Morgan and MoLFormer forests only just exclude it on the worse side. COX-1 intervals are wide with four groups. |

## Folder layout

```
README.md
.gitignore
data/       compound_structures.csv, assay_compound_labels.csv, sensitivity_splits.csv, chembl_status.json, NOTICE.md
results/    one dated folder per analysis (see the Results map)
paper/      the three report versions (PDF, DOCX, Markdown source), build manifests, verification files
figures/    figure images as embedded in the reports
code/       analysis, sweep and plotting scripts, requirements.txt, requirements-resolved.txt
```

Figures: `figures/` holds 11 images used in the reports (the submitted short revised report uses six of them, for example `sweep_validation_selected_short_revised.png` and `within_assay_potency.png`). Figure 11 of the longer reports belongs to the Appendix B pilot and appears only inside those papers. Some scripts sit in two places by design: `code/` holds the shared scripts, and a results folder keeps the exact copy that produced its outputs.

## Framing and design decisions

Four points that the paper does not state explicitly. They were written after submission, from what the artifacts show; none adds a new result.

**1. What the pretrained representation was expected to add, and what the comparison showed.** MoLFormer embeddings come from a model trained on large numbers of molecular strings, so the hope was that they would encode chemical similarity beyond the local substructures that Morgan fingerprints record, and so transfer better to unfamiliar scaffolds and publications. The comparison showed no such benefit: with the same random-forest learner in the 111-configuration sweep, the MoLFormer forest scored 1.0119 and the Morgan forest 1.0122 on COX-2, essentially identical, and both are above the 0.9705 baseline. In the separate sensitivity run (the forests used in Table 1) the MoLFormer forest scored 1.0087 against 1.0403 for Morgan; both are still above the baseline, and the group-level intervals of their gaps to the baseline are [+0.0006, +0.0661] and [+0.0032, +0.1305]. No paired test between the two representations was run, so we do not claim that the 0.03 difference in that run is real or absent. On COX-1 the MoLFormer forest (1.3183) is also lower than Morgan (1.4831 in the sweep) but above the 1.2134 baseline.

**2. Why one learner (a random forest) was used for both representations.** A single 200-tree random forest, with depth chosen on validation error, was used so that the representation was the only thing that changed between the dense 768-dimensional embedding and the sparse binary fingerprint; a forest needs no feature scaling and has few settings to tune, which suits training sets of this size (840 COX-2 rows, 107 COX-1 rows). The caveat is real: a learner can favor one representation over the other (tree splits are a natural fit for sparse binary bits and a less natural one for dense embedding coordinates; we did not test that explanation), so a null result with one learner could reflect the learner rather than the representation. The broader sweep is the guard against that. It crossed 12 representations (including MoLFormer, several Morgan variants, Avalon, MACCS, RDKit descriptors and two combinations) with 12 learner settings (ridge, lasso, elastic net, linear and RBF SVR, two kNN variants, random forest, extra trees, histogram gradient boosting, Gaussian process, MLP), 111 configurations per target in total, and none beat the COX-2 baseline. That is evidence that the null is not an artefact of choosing the forest.

**3. What biological evidence would show a shared mechanism.** Proximity in an embedding or fingerprint space is not evidence that two compounds act on the same target in the same way. What would count: measured inhibition of both human isoforms (COX-1 and COX-2) by the compound in a common assay, with a reference drug in the same experiment; full dose-response curves rather than single concentrations; authenticated, characterized purified material; and independent replicates, ideally from a second laboratory. Even then, in-vitro inhibition is not evidence of an effect after oral dosing, which would additionally need unbound-exposure data. The paper's Discussion lists the same elements as the next test.

**4. What would have counted as the pretrained representation NOT helping.** Criterion: the MoLFormer model fails to help if, on the fixed joint publication-scaffold test set, its weighted test RMSE is not lower than the weighted training-mean baseline, and the 95% interval of its gap to the baseline (resampling connected groups) does not lie entirely below zero. By that criterion it did not help: 1.0119 (sweep) and 1.0087 (sensitivity run) against 0.9705, with the group-level gap interval [+0.0006, +0.0661]. Honest status of this statement: the split and the baseline were fixed before any model was scored (`data/sensitivity_splits.csv`), but the wording of this criterion was written down after the results were known, so it was not preregistered.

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

Included: the results folders above, the figures, the analysis and plotting code, three ChEMBL-derived data tables, and the three report versions.

Not included: the raw ChEMBL API cache, embedding and feature files, model weights, per-record activity evidence tables, herb-to-constituent evidence tables and per-compound predictions for the project's candidate TCM compounds, the course slide deck, and the reading library. Appendix B of the longer reports describes a separate binding-affinity pilot; its code, data and results are not part of this repository. Hypothesis-generating predictions for candidate compounds are not provided here and should not be read as experimental results.

## Limits worth knowing

- The ChEMBL activity sample is bounded and not an unbiased sample of all COX literature.
- Several published values are measured in different assays and species contexts; the study keeps assay rows separate and never aggregates across assays.
- Within-publication analyses cover only 10 publications (3 for the scaffold-transfer contrast).
- COX-1 evidence rests on 36 test compounds in four connected groups.
- Historical result files are preserved as run. Corrections appear as dated errata or new folders, not rewrites.

## License

No license has been chosen for the code or results yet.
