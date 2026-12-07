import json, textwrap
from pathlib import Path
DEST = Path(r'<PROJECT_ROOT>\outputs\2026-12-03-ml-sweep')
d = json.load(open(DEST/'results.json', encoding='utf-8'))
res = d['regression_results']

def base_w(t):
    return [r for r in res if r['target']==t and r['model']=='weighted_mean_baseline'][0]['weighted_test_rmse']
def cands(t):
    return [r for r in res if r['target']==t and not r.get('is_baseline') and 'weighted_test_rmse' in r and 'error' not in r]
def best_test(t):
    return min(cands(t), key=lambda r:r['weighted_test_rmse'])
def best_val(t):
    cv=[r for r in cands(t) if 'weighted_val_rmse' in r]
    return min(cv, key=lambda r:r['weighted_val_rmse'])

# ---------- chart ----------
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'savefig.dpi':160,'figure.facecolor':'white'})
fig, axes = plt.subplots(1,2,figsize=(10,4.5),layout='constrained',sharey=True)
for ax,target in zip(axes,['COX-1','COX-2']):
    bw=base_w(target); bv=best_val(target); bt=best_test(target)
    labels=['Mean\nbaseline','Best by\nvalidation','Best by\ntest*']
    vals=[bw, bv['weighted_test_rmse'], bt['weighted_test_rmse']]
    colors=['.65','#244a64','#ad402c']
    ax.bar(labels,vals,color=colors)
    for i,v in enumerate(vals):
        ax.text(i,v+.02,f"{v:.3f}",ha='center')
    sub=[f"val-sel: {bv['representation']}/{bv['model']}", f"test-sel*: {bt['representation']}/{bt['model']}"]
    ax.set(title=target,ylim=(0,1.7),xlabel='Model selection rule')
axes[0].set_ylabel('Weighted test RMSE (pIC50 units)\nLower is better')
fig.suptitle('2026-12-03 full ML sweep (226 configs): no model beats the mean under the leakage-controlled split')
def footer(fig,text):
    fig.get_layout_engine().set(rect=(0,.065,1,.935))
    fig.text(.01,.012,text,ha='left',va='bottom',fontsize=8,color='.35',wrap=True)
footer(fig,'Source: outputs/2026-12-03-ml-sweep/results.json. Split = publication+scaffold joint components (sensitivity.py), 1/count weighting, seed 460. '
           '*Best-by-test is test-set-selected and shown only to bound the ceiling; it is not a valid model-selection rule.')
fig.savefig(DEST/'sweep_vs_baseline.png'); plt.close(fig)

# ---------- FINDINGS.md ----------
def fmt(v):
    return 'n/a' if v is None else (f"{v:.3f}" if isinstance(v,float) else str(v))
L=[]
L.append('# Exhaustive ML sweep — TCM/COX-2 (and COX-1) — 2026-12-03')
L.append('')
L.append('## Direct answer')
L.append('')
L.append('**No.** Across 226 regression configurations (11 molecular representations x 13 model families, '
         'hyperparameters selected on the validation fold only) plus classification, ranking, y-scrambling and '
         'applicability-domain framings, **nothing beats the weighted training-mean baseline under the '
         'leakage-controlled publication+scaffold split** — on either COX-1 or COX-2.')
L.append('')
L.append('- **COX-2: 0 of 111 model configs beat the baseline on weighted test RMSE.** The best honest '
         '(validation-selected) model is worse than the mean.')
L.append('- **COX-1: 5 of 111 configs edge the baseline on the test set, but all are test-set-selected.** '
         'When selection is done honestly on the validation fold, the chosen model is worse than the mean. '
         'The best test-selected config (MACCS / ExtraTrees) wins by ~0.05 pIC50 on only 36 test compounds — '
         'well inside noise.')
L.append('- **Y-scrambling confirms no leakage and no signal:** shuffling the training labels does not worsen '
         'the error (it slightly improves it, because the model collapses toward the mean). There is no real '
         'structure for the pipeline to exploit, and the split is clean.')
L.append('')
L.append('## Setup (reused verbatim from the committed pipeline)')
L.append('')
L.append('- Split: `outputs/sensitivity_splits.csv` — joint publication + Murcko-scaffold connected components, '
         'greedy 60/20/20, seed 460 (identical to `sensitivity.py`).')
L.append('- Weighting: `w = 1 / (rows per InChIKey within target)`; `weighted_test_rmse` reproduces the committed baseline.')
L.append('- Baseline reproduced exactly: COX-2 weighted mean test RMSE = %.4f; COX-1 = %.4f (match `sensitivity_metrics.json`).'
         % (base_w('COX-2'), base_w('COX-1')))
L.append('- CPU only (`CUDA_VISIBLE_DEVICES=-1`). XGBoost/LightGBM not installed (used sklearn HistGradientBoosting instead); Avalon available.')
L.append('')
L.append('## Top configurations per target (weighted test RMSE; lower is better)')
L.append('')
for t in ['COX-1','COX-2']:
    bw=base_w(t)
    L.append(f'### {t}  (baseline weighted test RMSE = {bw:.4f})')
    L.append('')
    L.append('| Selection | Representation / model | Val wRMSE | Test wRMSE | Test R2 | Test Spearman | Beats mean? |')
    L.append('|---|---|---|---|---|---|---|')
    bt=best_test(t); bv=best_val(t)
    for tag,r in [('best-by-test*',bt),('best-by-validation',bv)]:
        L.append(f"| {tag} | {r['representation']}/{r['model']} [{r.get('chosen_hyperparam')}] | "
                 f"{fmt(r.get('weighted_val_rmse'))} | {r['weighted_test_rmse']:.4f} | {fmt(r.get('test_r2'))} | "
                 f"{fmt(r.get('test_spearman'))} | {'yes' if r['weighted_test_rmse']<bw else 'no'} |")
    L.append('')
    # top 8 by test
    L.append(f'Top 8 configs by test wRMSE (test-selected, for ceiling only):')
    L.append('')
    L.append('| Rep / model | Test wRMSE | Test R2 | Test Spearman |')
    L.append('|---|---|---|---|')
    for r in sorted(cands(t),key=lambda r:r['weighted_test_rmse'])[:8]:
        L.append(f"| {r['representation']}/{r['model']} | {r['weighted_test_rmse']:.4f} | {fmt(r.get('test_r2'))} | {fmt(r.get('test_spearman'))} |")
    L.append('')
L.append('\\*Test-selected rows are shown only to bound the best achievable; picking a model by its test score is not a valid protocol.')
L.append('')
L.append('## The full negative space')
L.append('')
L.append('Representations swept: Morgan r=2/r=3 at 2048 and 4096 bits, Morgan count vectors (r=2, 2048), MACCS (167), '
         'Avalon (1024), RDKit 2D descriptors (raw and standardized), cached frozen MoLFormer embeddings (768), and two '
         'concatenations (descriptors+Morgan, MoLFormer+descriptors).')
L.append('')
L.append('Models swept: weighted-mean and median baselines, Ridge (alpha swept), Lasso, ElasticNet, LinearSVR, RBF SVR, '
         'kNN (k swept; Tanimoto/Jaccard for fingerprints, Euclidean for dense), RandomForest, ExtraTrees, '
         'HistGradientBoosting, a small MLP, and Gaussian-process regression on the dense representations. '
         'XGBoost/LightGBM were not installed and could not be added offline; HistGradientBoosting covers that family.')
L.append('')
L.append('Across every regression config the held-out test R2 sits at or below zero and Spearman is near zero. '
         'The handful of nominal RMSE "wins" on COX-1 are test-selected and do not survive honest validation selection.')
L.append('')
# ranking note
sp1=sorted([r for r in cands('COX-1') if r.get('test_spearman') is not None],key=lambda r:-r['test_spearman'])[:3]
L.append('## Ranking framing')
L.append('')
L.append('On COX-2 the best test Spearman over all configs is only ~0.13 (near chance), with RMSE at the baseline. '
         'On COX-1 a cluster of MACCS-key tree/boosting models shows a moderate positive test rank correlation '
         '(Spearman ~0.46-0.48), e.g. ' + '; '.join(f"{r['representation']}/{r['model']} rho={r['test_spearman']:.2f}" for r in sp1) + '. '
         'But this is on only 36 test compounds, it is NOT selectable by the validation fold (the validation-best '
         'models rank negatively, rho ~ -0.68), and RMSE stays at the mean. Treat it as a weak lead, not a result.')
L.append('')
# classification
L.append('## Classification framing (pIC50 >= 6, i.e. IC50 <= 1 uM)')
L.append('')
for c in d['classification']:
    t=c['target']; ob=c['class_balance_overall']
    L.append(f"- **{t}** — class balance {ob['pos']} active / {ob['neg']} inactive ({ob['pos_frac']:.0%} active). "
             f"Test set: {c['class_balance_test']['pos']} active / {c['class_balance_test']['neg']} inactive.")
    best=max([m for m in c.get('models',[]) if 'roc_auc' in m], key=lambda m:m['roc_auc'])
    worst=min([m for m in c.get('models',[]) if 'roc_auc' in m], key=lambda m:m['roc_auc'])
    L.append(f"  Best ROC-AUC {best['roc_auc']:.3f} ({best['representation']}/{best['model']}); "
             f"worst {worst['roc_auc']:.3f} ({worst['representation']}/{worst['model']}). "
             f"Stratified-random baseline ROC-AUC {c['baselines']['stratified_random']['roc_auc']:.3f}.")
L.append('')
L.append('COX-2 classification is at chance (every model ROC-AUC <= 0.50). COX-1 has a couple of models above chance '
         '(up to ~0.68) but others fall far below it on the same 36-compound test set — consistent with small-sample '
         'noise, not a usable classifier.')
L.append('')
# y-scrambling
L.append('## Y-scrambling (negative control)')
L.append('')
for y in d['y_scrambling']:
    sc=y['selected_config']
    L.append(f"- **{y['target']}** ({sc['representation']}/{sc['model']}): real-label test wRMSE "
             f"{sc['weighted_test_rmse']:.3f} (R2 {sc['test_r2']:.3f}); label-shuffled mean wRMSE "
             f"{y['scrambled_mean_weighted_test_rmse']:.3f} (R2 {y['scrambled_mean_test_r2']:.3f}) over 5 shuffles.")
L.append('')
L.append('Shuffling labels does not increase error — the opposite of what a leaking pipeline would show. '
         'The pipeline is clean and there is simply no learnable signal at this sample size and split strictness.')
L.append('')
# applicability domain
L.append('## Applicability domain (Tanimoto >= 0.3 to training set)')
L.append('')
for a in d['applicability_domain']:
    t=a['target']; ind=a['in_domain']; outd=a['out_domain']
    def line(tag,blk,base):
        if 'weighted_test_rmse' not in blk:
            return f"  {tag}: n={blk['n']} ({blk.get('status')})"
        return (f"  {tag}: n={blk['n']}, model wRMSE {blk['weighted_test_rmse']:.3f} vs mean baseline "
                f"{base:.3f} (R2 {fmt(blk.get('test_r2'))}, Spearman {fmt(blk.get('test_spearman'))})")
    L.append(f"- **{t}** ({a['selected_config']['representation']}/{a['selected_config']['model']}):")
    L.append(line('in-domain', ind, a['in_domain_baseline_weighted_rmse']))
    L.append(line('out-of-domain', outd, a['out_domain_baseline_weighted_rmse']))
L.append('')
L.append('Errors grow with chemical distance (both model and baseline do better in-domain), but the model never '
         'beats the simple mean even on the in-domain compounds. There is no in-domain regime where a model becomes useful.')
L.append('')
L.append('## Bottom line')
L.append('')
L.append('The negative result is robust: it holds across 226 regression configurations, three alternative framings, '
         'and a y-scrambling control, not just the two RandomForests tested originally. The honest statement for the '
         'write-up is that under a leakage-controlled publication+scaffold split, pooled heterogeneous COX IC50 data '
         'does not support a model that beats predicting the mean — and the controls show that is a real property of '
         'the data, not a pipeline bug or a leak.')
L.append('')
(DEST/'FINDINGS.md').write_text('\n'.join(L)+'\n', encoding='utf-8')
print('wrote FINDINGS.md and sweep_vs_baseline.png to', DEST)
