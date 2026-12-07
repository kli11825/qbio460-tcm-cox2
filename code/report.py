"""Generate a candid findings report, plots and a lightweight analysis notebook."""
import platform
from datetime import datetime,timezone
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import *

def main():
    c=read(OUT/'curation_summary.json');plan=read(OUT/'benchmark_plan.json');fm=read(OUT/'feature_metadata.json')
    metrics=read(OUT/'model_metrics.json')['results'];explore=read(OUT/'exploration_summary.json')
    docs=read(CACHE/'documents.json') if (CACHE/'documents.json').exists() else {}
    seeds=read(OUT/'seed_compounds.json');neighbors=pd.read_csv(OUT/'nearest_reference_drugs.csv')
    chunks=['# QBIO 460: anti-inflammatory molecular comparison\n\nKevin Li and Andy Wu\n',
            'This is an exploratory computational study. A fitted COX predictor, where available, is an assay-specific benchmark; predictions and structural similarity do not validate TCM efficacy.\n',
            '## What was actually run\n',
            f"- Standardized {c['unique_standardized_structures']:,} molecular structures with RDKit, preserving original seed SMILES.\n- Curated {c['deduplicated_experiments']:,} experiment records after removing {c['exact_experiment_duplicates_removed']} exact duplicates.\n- Retained {c['eligible_measurements']:,} measurements passing the explicit human-enzyme, target-description and data-quality filters.\n- Aggregated {c['assay_compound_labels']:,} labels only within the same assay and molecule.\n- Compared {len(seeds)} project compounds: six reference drugs and {len(seeds)-6} TCM candidates.\n",
            f"- MoLFormer feature extraction: {fm['molformer']['status']}. Morgan fingerprints use RDKit radius 2, 2,048 bits and chirality.\n",
            '## Data and annotation checks\n',
            'The live ChEMBL query requested exact numeric IC50 records with nM units for CHEMBL221 and CHEMBL230. Source pages, pagination totals, UTC dates, and access logs are retained in data/cache. Audit records supplement these pages, with duplicate activity and experiment keys removed. The live filtered query can be complete without being representative of all target biology: inequalities, other endpoints and unmeasured compounds are not covered by that query.\n',
            'A large COX-2-labeled assay (CHEMBL5732036) describes a human PTGES enzyme protocol. It was excluded because its text does not confirm COX-2. Unknown-origin assays, cellular contexts, database duplicate flags and unresolved species are also excluded. Target accession and confidence score alone are insufficient. All rejection reasons are retained in activity_evidence.csv.\n',
            'Herb links are evidence annotations, not independent biological replicates. Provisional or unconfirmed links remain visible. Quercetin is not counted as a confirmed Coptis constituent. The available data still do not establish the original matched human COX validation pilot across two herbs.\n',
            '## Scaffold-separated benchmark\n',
            plan['cohort_rule']+'\n\n'+plan['split_method']+'\n\n'+plan['scope']+'\n']
    for t in plan['targets']:
        chunks.append(f"### {t['target']}\n\nStatus: {t['status']}.\n")
        if t['status']=='planned':
            chunks.append(f"Assay {t['assay_id']}: {t['compounds']} compounds, {t['scaffolds']} scaffolds, split counts {t['split_counts']}. These are feasibility thresholds, not a power calculation.\n")
            for d in t['document_ids']:
                doc=docs.get(d,{})
                chunks.append(f"Source {d}: {doc.get('title','metadata unavailable')} ({doc.get('year','unknown')}). DOI: {doc.get('doi') or 'not provided'}; PMID: {doc.get('pubmed_id') or 'not provided'}.\n")
        else:chunks.append('No supervised result is reported for this target. Eligible assays do not meet the stated cohort/split criteria.\n')
    if (OUT/'sensitivity_metrics.json').exists():
        cross=read(OUT/'sensitivity_metrics.json')['results'];crossplan=read(OUT/'sensitivity_plan.json')
        chunks.extend(['## Separate cross-study sensitivity analysis\n',crossplan['protocol']+'\n\n'+crossplan['assay_heterogeneity']+'\n',
            'This analysis pools separate assay rows at a common exact human IC50 endpoint to test sensitivity across studies. It does not claim that the protocols are interchangeable. Each compound receives total weight one within its split, so multiple assay rows do not inflate its influence. No activity values are averaged across assays. Target-specific forests are selected on weighted validation RMSE; the held-out test remains separate.\n'])
        for t in crossplan['targets']:
            chunks.append(f"- {t['target']}: {t['status']}; {t['unique_compounds']} unique compounds across {t['publications']} source documents, {t['joint_components']} connected components.\n")
            if 'split_diagnostics' in t:
                for part,d in t['split_diagnostics'].items():chunks.append(f"  {part}: {d['compounds']} compounds, {d['publications']} documents, {d['scaffolds']} scaffolds.\n")
        for m in cross:
            rho=m['test']['spearman'];rh='undefined' if rho is None else f'{rho:.3f}'
            chunks.append(f"- {m['target']} / {m['model']}: compound-weighted held-out RMSE {m['weighted_test_rmse']:.3f}; unweighted row-level Spearman {rh}.\n")
        chunks.append('These are exploratory cross-study results with residual protocol and publication-selection bias. Source guards use documented metadata/title rules and have not manually authenticated every original experiment. They do not establish the original matched herbal pilot. Full settings, joint-component bootstrap intervals and separate exploratory seed predictions are in sensitivity_metrics.json and sensitivity_exploratory_seed_predictions.csv. Any apparent superiority is limited to this fixed split and has not been replicated externally.\n')
        learned=[m for m in cross if m['model']!='weighted_training_mean']
        if learned and not any(m.get('beat_mean_baseline_on_this_split',False) for m in learned):
            chunks.append('**Neither learned representation beats the training-mean baseline for either target on the fixed held-out partitions.** The test rank correlations are also nonpositive. This run provides no support for reliable target-activity generalization across the held-out publications/scaffolds. Seed predictions are retained as explicitly unreliable model outputs for inspection, not useful potency estimates or validation of TCM. The test set was not used to change model settings after this result.\n')
        if cross:
            sf,axs=plt.subplots(1,2,figsize=(11,4),squeeze=False)
            for ax,target in zip(axs[0],TARGETS):
                ms=[m for m in cross if m['target']==target]
                ax.bar(range(len(ms)),[m['weighted_test_rmse'] for m in ms],color=['#888888','#245b86','#ba693e'][:len(ms)])
                ax.set_xticks(range(len(ms)),[m['model'].replace('_','\n') for m in ms],fontsize=8);ax.set_title(target);ax.set_ylabel('Compound-weighted RMSE (pIC50)')
            sf.suptitle('Cross-study sensitivity: publications and scaffolds kept together');sf.tight_layout();sf.savefig(OUT/'cross_study_rmse.png',dpi=160);plt.close(sf)
            chunks.append('![Cross-study sensitivity](cross_study_rmse.png)\n')
        if (OUT/'distribution_diagnostics.json').exists():
            chunks.append('![Distribution diagnostics](distribution_diagnostics.png)\n\nThese diagnostics were calculated after the fixed evaluation and were not used to change the models, split seeds or cohorts. Cross-study label and chemistry shifts help explain why similarity or validation performance need not transfer to new publications.\n')
    for m in metrics:
        corr='undefined for constant predictions' if m['test']['spearman'] is None else f"{m['test']['spearman']:.3f}"
        chunks.append(f"- {m['target']} / {m['model']}: held-out RMSE {m['test']['rmse']:.3f} pIC50 units; Spearman {corr}.\n")
    chunks.extend(['\nThe implemented benchmark uses 200-tree forests, selects maximum depth (8 or unlimited) on validation RMSE only, and calculates test scores after selection. When a valid cohort exists, the final forest retains training-only membership. Bootstrap intervals resample test scaffolds. See model_metrics.json for the current execution status.\n',
                   '## Molecular comparisons\n',
                   'PCA, k-means exploration, and similarities describe the 20 project compounds. MoLFormer cosine similarity and Morgan Tanimoto similarity are different metrics and cannot be compared numerically as though they share a scale. K-means k is chosen among 2-5 using silhouette for descriptive exploration only; no group-separation significance claim is made.\n',
                   '![Representation PCA](representation_pca.png)\n\n![Morgan similarities](morgan_similarity.png)\n'])
    if fm['molformer']['status']=='computed':chunks.append('![MoLFormer similarities](molformer_similarity.png)\n')
    if metrics:
        fig,ax=plt.subplots(figsize=(8,4));labels=[m['target']+'\n'+m['model'].replace('_',' ') for m in metrics]
        ax.bar(range(len(metrics)),[m['test']['rmse'] for m in metrics],color=['#8a8a8a' if m['model']=='training_mean' else '#245b86' if m['model'].startswith('morgan') else '#ba693e' for m in metrics])
        ax.set_xticks(range(len(metrics)),labels,fontsize=8);ax.set_ylabel('Held-out RMSE (pIC50)');ax.set_title('Single-assay scaffold-separated benchmark\nOne small test set; not clinical validation')
        fig.tight_layout();fig.savefig(OUT/'benchmark_rmse.png',dpi=160);plt.close(fig)
        chunks.append('![Held-out benchmark](benchmark_rmse.png)\n')
    chunks.extend(['## Predictions and their limits\n',
                   'The prediction stage is conditional on a valid benchmark. If no cohort passes the gates, exploratory_predictions.csv has no prediction records. When executed, every prediction names its assay, feature representation and maximum training-set Morgan similarity. Similarity below 0.3 receives a heuristic extrapolation flag, not a calibrated uncertainty interval. All reference drugs and candidate constituents, including stereoisomers sharing their connectivity keys, are excluded from training. No predictions are substituted for missing measurements.\n',
                   '## Reproduction and limitations\n',
                   f"MoLFormer: {MODEL_ID}, immutable compatibility revision {REVISION}. The official pretrained weights were hash-verified and held frozen. Inputs are canonical non-isomeric SMILES to match pretraining; chemical identity curation preserves isomeric structure. Pooling uses the official pooler_output with deterministic_eval=True and seed {SEED}. No SMILES were silently truncated. The model was pretrained on PubChem/ZINC; overlap of project molecules with unsupervised pretraining is possible and has not been excluded. This is downstream label separation, not proof of absence from pretraining.\n",
                   'A development cohort from CHEMBL5241111 initially produced numerical scores, but source review identified it as the review article https://doi.org/10.1039/d1md00280e and found constant validation labels. That run was rejected, its trained forests moved to rejected_review_cohort/, and its scores retained only in rejected_review_cohort_diagnostic.json for transparency. They are not final performance results. Review/secondary-QSAR source guards and label-diversity checks were then added. Primary experiments must be traced before those compiled values can become eligible.\n\nPooled assay records are not treated as comparable labels. Single-assay results do not establish transfer to another laboratory, publication, target or whole herb. Source access, database annotations, normalization, scaffold definitions and the selected endpoint constrain conclusions. The optional geometric/associative-memory architecture is not implemented as part of this core run.\n',
                   'Run the stages in README.md. Verification includes species/target label guards, pIC50 conversion, salt normalization, stereochemistry retention, and disjoint scaffolds/experiments across train, validation and test. The input hashes, exact package versions and model weight checksum are in verification.json.\n',
                   '## References\n\nRoss et al. (2022), Large-scale chemical language representations capture molecular structure and properties. https://doi.org/10.1038/s42256-022-00580-7\n\nZdrazil et al. (2024), The ChEMBL Database in 2023. https://doi.org/10.1093/nar/gkad1004\n\nRDKit documentation: https://www.rdkit.org/docs/GettingStartedInPython.html\n'])
    (OUT/'FINDINGS.md').write_text('\n'.join(chunks),encoding='utf-8')
    write_notebook()
    print('Report, notebook and available analysis plots written',flush=True)

def write_notebook():
    cells=[]
    def add(kind,source):
        d={'id':'cell-'+str(len(cells)),'cell_type':kind,'metadata':{},'source':source.splitlines(keepends=True)}
        if kind=='code':d.update({'execution_count':None,'outputs':[]})
        cells.append(d)
    add('markdown','# QBIO 460: anti-inflammatory molecular comparison\nKevin Li and Andy Wu\n\nRead the generated results and inspect their provenance. Predictions are exploratory, not experimental validation. Run the scripts in README.md to rebuild results. This notebook does not launch network requests or training automatically.')
    add('code',"from pathlib import Path\nimport json, pandas as pd\nfrom IPython.display import display, Image\nROOT = Path.cwd()\nif not (ROOT / 'common.py').exists():\n    ROOT = ROOT / 'qbio460_project'\nOUT = ROOT / 'outputs'\ndef load(name): return json.loads((OUT / name).read_text(encoding='utf-8'))\nload('curation_summary.json')")
    add('markdown','## Evidence and exclusions\nThe same molecule may occur in several herbs or assay records. Missing activity is unknown. Inspect exclusion reasons before treating a row as a compatible human enzyme label.')
    add('code',"evidence = pd.read_csv(OUT / 'activity_evidence.csv')\ndisplay(evidence.groupby(['target', 'eligible']).size())\ndisplay(evidence[['chembl_id','target','assay_id','endpoint','pIC50','exclusion_reasons']].head(12))")
    add('code',"display(load('benchmark_plan.json'))\nsplits = pd.read_csv(OUT / 'benchmark_splits.csv')\ndisplay(splits.groupby(['target','split']).agg(compounds=('inchikey','nunique'),scaffolds=('scaffold','nunique')))")
    add('markdown','## Molecular representations\nPCA and similarity describe chemistry. Proximity is not evidence of measured anti-inflammatory activity.')
    add('code',"display(Image(filename=str(OUT / 'representation_pca.png')))\ndisplay(pd.read_csv(OUT / 'nearest_reference_drugs.csv'))")
    add('markdown','## Held-out evaluation\nOne compatible assay is modeled at a time. All reference/candidate connectivity identities are withheld from training. Bootstrap intervals are exploratory with few test scaffolds.')
    add('code',"display(load('model_metrics.json'))\nif (OUT / 'benchmark_rmse.png').exists():\n    display(Image(filename=str(OUT / 'benchmark_rmse.png')))\npredictions = OUT / 'exploratory_predictions.csv'\nif predictions.stat().st_size > 3:\n    display(pd.read_csv(predictions))")
    add('markdown','## Separate cross-study sensitivity\nThis exploratory model retains separate assay rows and holds out connected publication/scaffold groups. Assay heterogeneity remains. These results do not establish matched TCM validation or assay-calibrated potency. Check whether each learned model beats the mean baseline; when it does not, its seed predictions are not reliable potency estimates.')
    add('code',"display(load('sensitivity_plan.json'))\nmetrics = load('sensitivity_metrics.json')['results']\ndisplay(pd.DataFrame([{'target':m['target'], 'model':m['model'], 'weighted_test_RMSE':m['weighted_test_rmse'], 'test_Spearman':m['test']['spearman'], 'beats_mean_baseline':m.get('beat_mean_baseline_on_this_split')} for m in metrics]))\nif (OUT / 'cross_study_rmse.png').exists():\n    display(Image(filename=str(OUT / 'cross_study_rmse.png')))\nseed_predictions = OUT / 'sensitivity_exploratory_seed_predictions.csv'\nif seed_predictions.exists() and seed_predictions.stat().st_size > 3:\n    display(pd.read_csv(seed_predictions))\nif (OUT / 'distribution_diagnostics.png').exists():\n    display(Image(filename=str(OUT / 'distribution_diagnostics.png')))")
    add('markdown','## Reproducibility\nThe manifest records source hashes, package versions and model weight checksum. Read outputs/FINDINGS.md for limitations and interpretation.')
    add('code',"load('verification.json')")
    write(ROOT/'analysis.ipynb',{'cells':cells,'metadata':{'kernelspec':{'display_name':'Python 3 (QBIO project environment)','language':'python','name':'python3'},'language_info':{'name':'python','version':platform.python_version()}},'nbformat':4,'nbformat_minor':5})

if __name__=='__main__':main()
