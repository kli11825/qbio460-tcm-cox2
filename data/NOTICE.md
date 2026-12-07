# data/ notice

Source: ChEMBL (https://www.ebi.ac.uk/chembl/), release ChEMBL_37 dated 2026-05-01 (see `chembl_status.json`, the status record returned by the ChEMBL web service when the data was retrieved). Only exact-IC50 human COX-1 / COX-2 records passing the project's curation gates are represented. ChEMBL IDs are preserved.

Files
- `compound_structures.csv` (4,939 rows): standardized structures (RDKit cleanup, fragment parent, uncharger; tautomers not pooled), InChIKey, Murcko scaffold, ChEMBL ID, and descriptors computed locally with RDKit (molecular weight, logP, TPSA, H-bond donors/acceptors, rotatable bonds, rings).
- `assay_compound_labels.csv` (1,660 rows): one label per (assay, standardized compound), with ChEMBL assay/document IDs, source DOI and title, and pIC50. Aggregation is a median only within the same assay and compound; groups whose pIC50 range exceeds 1 are excluded; values are never aggregated across assays.
- `sensitivity_splits.csv` (1,579 rows): the eligible rows of the label table with the publication-scaffold `component` and the train/validation/test `split` used in the analyses (seed 460, label-blind greedy allocation).

Licence of the underlying data: ChEMBL states that its data is available under the Creative Commons Attribution-ShareAlike 3.0 Unported licence (https://creativecommons.org/licenses/by-sa/3.0/) and asks users to cite: Mendez D, et al. ChEMBL: towards direct deposition of bioassay data. Nucleic Acids Res. 2019;47(D1):D930-D940. doi:10.1093/nar/gky1075. Adaptations of ChEMBL data must be redistributed under the same licence and marked as modified; these tables are adaptations (filtered, standardized and aggregated). Whether and how that applies to this repository's own licence is an open decision for the repository owner.

Not included: the raw API cache, per-record exclusion tables, and any data about herbs or herb-constituent links.
