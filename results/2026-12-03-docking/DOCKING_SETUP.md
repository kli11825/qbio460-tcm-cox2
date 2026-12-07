# Docking arm setup (built on the Linux box, CPU only, 8 cores shared with other jobs)
Date built: 2026-12-03. All numbers below come from files in this folder.

## Versions
- AutoDock Vina 1.2.7 (prebuilt binary `bin/vina`; `pip install vina` failed: no Boost headers)
- gnina v1.3.2 (`bin/gnina`; also `bin/gnina131` v1.3.1)
- Open Babel 3.1.1 (pip `openbabel-wheel` 3.1.1.23), Meeko 0.8.0, RDKit 2026.9.3, gemmi 0.7.5, scipy 1.18.1, numpy 2.5.5, pandas 3.1.2, Python 3.13.5
- venv: `venv/`; `source env.sh` activates it and sets LD_LIBRARY_PATH for gnina.

## Receptor
- **3LN1** (celecoxib bound, 2.40 A, Mus musculus COX-2, RCSB title "Structure of celecoxib bound at the COX-2 active site"). Chain A kept; ligand CEL A682 used as reference.
- **5KIR was NOT used: its title is "The structure of Vioxx bound to human COX-2" (rofecoxib), not celecoxib.** The task brief's premise about 5KIR was wrong. Consequence: receptor is murine, not human (3LN1 is the celecoxib-bound alternative named in the brief). I did not verify human/mouse active-site sequence identity here; do not claim it.
- Prep: chain A ATOM records only (4474 atoms); waters, NAG, BOG, HEM and CEL removed; hydrogens added at pH 7.4 with obabel `-p 7.4`; rigid receptor PDBQT via `obabel -xr` -> `receptor/3LN1_A_rec.pdbqt`.
- Heme: **removed** (it sits in the peroxidase site, away from the cyclooxygenase channel where celecoxib binds); so Fe/heme effects are not modelled. Not tested whether keeping it changes anything.
- Flexible residues: none (rigid receptor).

## Box (`box_config.json`)
Center (30.989, -22.284, -16.507) = centroid of the 26 crystal CEL heavy atoms; size 22 x 22 x 22 A (ligand extent 10.4 x 5.5 x 8.9 A plus margin); exhaustiveness 16, 9 modes, seed 42.

## Positive control (redock) — PASSED
Celecoxib built from SMILES (RDKit ETKDG random conformer, MMFF, Meeko), docked blind to its crystal pose within the box. Symmetry-aware heavy-atom RMSD, no realignment (RDKit CalcRMS), vs crystal CEL A682:
- Pose 1 (Vina -12.23 kcal/mol): **0.479 A** (pass, < 2.0). Poses 2-4: 6.16, 6.96, 5.68 A.
Files: `redock/redock_result.json`, `redock/out.pdbqt`, `redock.py`.
Caveat: one ligand, one seed; the crystal ligand's own pocket shape is baked into the receptor (cognate redock, the easiest test).

## gnina CPU feasibility
Works on CPU (`--no_gpu`). Needed workaround: pip nvidia-*-cu12 wheels for CUDA runtime libs and `libs/libnvToolsExt.so.1` (from pip nvidia-nvtx-cu11), all wired in `env.sh`. No GPU on this box.
- CNN `--score_only` of one pose: ~5 s wall (8 threads); via script ~9 s incl. conversion. Celecoxib top pose: CNNscore 0.988, CNNaffinity 8.06, gnina Affinity -12.52.
- Full gnina dock with CNN rescoring (exhaustiveness 8): 126 s for one ligand (box was loaded, load avg ~20). Top mode CNNscore 0.988, affinity -12.57. Input was the Vina-docked pose, so this is not an independent pose-recovery test; I did not compute its RMSD.

## Timing (Vina, exhaustiveness 16, 8 cpu, shared box load avg 8-24)
Sanity set (60 ligands): median 12.6 s, mean 25.2 s, min 6.3 s, one outlier 230 s (contention). Plan ~15-30 s/ligand.

## Sanity set (`sanity/`)
60 compounds randomly sampled (seed 0) from ChEMBL assay CHEMBL763870 (human COX-2 IC50, 304 unique molecules, single document CHEMBL1134614: Chavatte et al., J Med Chem 2001, 44, 3223, doi 10.1021/jm0101343, a CoMFA paper, so values are literature-compiled and mixed-assay, not a single-lab measurement). Values fetched via ChEMBL REST API (`sanity/a.json`); pIC50 = 9 - log10(IC50 nM); range 5.18-8.70 in the sample.
Result: **Spearman(-Vina score, pIC50) = 0.373, n = 60, p = 0.0033** (`sanity/sanity_merged.csv`). Modest; mostly one chemotype series (diaryl heterocycles), so it is not evidence about the TCM compounds. No true inactives/non-COX-2 compounds were included.

## Score an arbitrary SMILES list (the MSI-side step)
Input CSV with header `name,smiles`:
```
cd /workspace/docking-arm      # (on another machine: copy the folder; edit D= and paths in dock_smiles.py/box_config.json)
source env.sh
python dock_smiles.py compounds.csv scores.csv            # Vina only
python dock_smiles.py compounds.csv scores.csv --gnina    # + gnina CNN rescoring of top Vina pose
```
Output columns: vina_kcal (more negative = better), vina_sec, and with --gnina: Affinity, CNNscore, CNNaffinity.
Do not use this to claim potency; use it as a docking-score feature and compare against y-scrambled controls.

## Not done / limits
- Curated project compounds are not scored (list lives on the MSI).
- Heme-retained and human-structure receptor variants untested; no multi-seed redock; no gnina independent redock RMSD.
- Dependencies are Linux x86_64 here; moving to the Windows MSI would need a Vina win binary / gnina via WSL (gnina has no Windows build). Easier: run the scoring on this box after the compound list is copied over.
