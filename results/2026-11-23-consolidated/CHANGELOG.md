# Consolidated report change log

## Kevin's panel-goal and appendix decisions

This revision implements Kevin's explicit follow-up direction after the v3.1 audit. It changes the reporting goal and presentation; it adds no measurements, wider literature search, model training or external model evaluation.

- **Relaxed goal adopted retrospectively:** "one drug activity control plus several constituents in the same human recombinant COX-2 assay." Huai 2019 and Wang 2021 are the qualifying main panels. Huai has one celecoxib control plus four constituents (three exact and one censored IC50); Wang has one celecoxib control plus three constituents (two exact and one censored). Their material is Phellodendron/Zi-shen pill. Demethyleneberberine/palmatine links to Coptis remain provisional; berberine occurrence has separate manifest support. A qualifying panel is not proof of a Coptis-material effect.
- **Li 2026 is near-qualifying:** one celecoxib control and four purified monomers in the same reported human COX-2 PGE2 EIA. The paper identifies human Cayman enzyme without explicitly certifying recombinant origin. The unresolved paper-specific forms and supplementary replicate pattern remain visible. No non-recombinant origin is inferred from missing certification.
- **Original goal retained as unmet:** one shared assay with three drugs, three constituents and two selected herbs. No accepted activity assay has the three drug controls. The relaxed goal describes the smaller comparisons supported by this bounded literature and does not retroactively satisfy the original goal.
- **Zhou moved to Appendix A:** its potency panel/table, control-fold comparisons, conditional exposure comparisons and notebook displays now appear only in the appendix. Historical enzyme species remains uncertified; its celecoxib IC50 is 15.331 times Li's. All source data remain retained and labelled provisional.
- **External-model gate unchanged and unmet.** No models are trained, tuned or newly evaluated. No wider search is run.
- The report, notebook, HTML, figures and machine-readable gate status are regenerated in place. `gate_reassessment.json` preserves the legacy `matched_panel_met=false` as the **original** goal and adds an explicitly separate `relaxed_matched_panel_met=true`. [panel_assessment.json](panel_assessment.json) records the study classifications and source locators.

The [prior report](revision_history/01_before_panel_decision/FINDINGS.md), prior generator, gate assessment and verification record are preserved under `revision_history/01_before_panel_decision/`, with before-hashes. The follow-up folders, including v3.1, are read without rewriting them; their 84 files are checked against a revision-start hash snapshot. The original 95-artifact preservation check is also retained.

Fresh results from both requested test files, all notebook code cells and local-link/hash checks are recorded in [verification.json](verification.json). Execution uses the previously documented in-process IPython method because Windows denies Jupyter connection-file ACL changes; no permissions are relaxed.
