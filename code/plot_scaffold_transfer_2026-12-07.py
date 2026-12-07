# -*- coding: utf-8 -*-
"""Figure: scaffold transfer inside a single publication (QBIO460, 2026-12-07).

Standalone. Reads ONLY the frozen stage23_summary.json produced by
within_publication_2026-12-06.py and re-plots numbers already in FINDINGS.md.
Nothing is refitted, recomputed or re-derived; no historical file is written.

Deliberately NOT part of build_paper_figures.py, whose line 27 copies the
historical docking PNG and would revert the Figure 5 replot fix.
"""
import json, pathlib
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
S = json.loads((HERE / 'stage23_summary.json').read_text(encoding='utf-8'))
OUT_NAMES = ['scaffold_transfer_contrast.png']

agg = S['aggregate']
paired = S['paired_publications_with_both_splits']
per = S['per_publication']

rnd_real, rnd_scr = agg['random']['real'], agg['random']['scrambled']
scf_real, scf_scr = agg['scaffold']['real'], agg['scaffold']['scrambled']

pub_rand = sorted([r['mean_spearman_all_cells'] for r in per if r['split_kind'] == 'random'])
pub_scaf = sorted([r['mean_spearman_all_cells'] for r in per if r['split_kind'] == 'scaffold'])

# --- 2026-12-07 correction: the publication is the unit of analysis. Each publication
# contributes 36 fits (6 grid cells x 6 seeds) to the SAME 20-32 compounds, so those fits
# are replications of the analysis, not of the experiment. All tests below are paired
# across publications. Point estimates are unchanged; only the inference is.
R = [r for r in per if r['split_kind'] == 'random']
F = [r for r in per if r['split_kind'] == 'scaffold']
pA = stats.ttest_rel([r['mean_spearman_all_cells'] for r in R],
                     [r['scrambled_mean_spearman'] for r in R]).pvalue
both = sorted({r['document_id'] for r in R} & {r['document_id'] for r in F})
bR = {r['document_id']: r for r in R}
bF = {r['document_id']: r for r in F}
pB = stats.ttest_rel([bR[d]['mean_spearman_all_cells'] for d in both],
                     [bF[d]['mean_spearman_all_cells'] for d in both]).pvalue
pS = stats.ttest_rel([r['mean_spearman_all_cells'] for r in F],
                     [r['scrambled_mean_spearman'] for r in F]).pvalue

REAL = '#2f5d8a'
SCRAM = '#b9c4ce'
DOT = '#1b3a57'

fig, (axA, axB) = plt.subplots(1, 2, figsize=(11.0, 4.5),
                               gridspec_kw={'width_ratios': [1.55, 1.0]})

# ---- Panel A: all qualifying publications, by split type, against scrambled ----
xs = [0, 0.78, 2.05, 2.83]
vals = [rnd_real['mean'], rnd_scr['mean'], scf_real['mean'], scf_scr['mean']]
cols = [REAL, SCRAM, REAL, SCRAM]
axA.bar(xs, vals, width=0.68, color=cols, edgecolor='#33414d', linewidth=.7, zorder=2)

# per-publication dots sit just right of each real bar so they never sit under its label
for x, pts in ((0.30, pub_rand), (2.35, pub_scaf)):
    axA.scatter([x] * len(pts), pts, s=26, color=DOT, zorder=4,
                edgecolor='white', linewidth=.6)

for x, v in zip(xs, vals):
    axA.annotate(f'{v:+.4f}', (x - 0.12, v), textcoords='offset points',
                 xytext=(0, 7 if v >= 0 else -15), ha='center', fontsize=9.5,
                 fontweight='bold', color='#1b3a57', zorder=5)

axA.axhline(0, color='#55606b', linewidth=.9, zorder=3)
axA.set_xticks(xs)
axA.set_xticklabels(['real\n(10 pubs)', 'scrambled', 'real\n(3 pubs)', 'scrambled'], fontsize=9)
axA.set_ylabel('Out-of-fold Spearman (model vs measured pIC50)', fontsize=9.5)
axA.set_ylim(-0.30, 0.82)
axA.set_title('A. Inside one publication: random split vs whole-core split',
              fontsize=10.5, fontweight='bold', loc='left')
axA.annotate('random compound split', (0.39, -0.245), ha='center', fontsize=9.5,
             fontweight='bold', color='#33414d')
axA.annotate('Murcko-core separated', (2.44, -0.245), ha='center', fontsize=9.5,
             fontweight='bold', color='#33414d')
axA.annotate('each dot is one publication', (0.30, max(pub_rand)), textcoords='offset points',
             xytext=(11, 1), fontsize=8.5, color='#55606b', ha='left')
axA.annotate(f"paired over {len(R)} publications, p = {pA:.4f}",
             (0.39, 0.775), ha='center', fontsize=8.6, color='#55606b')
axA.annotate(f"paired over {len(F)} publications, p = {pS:.2f} (n.s.)",
             (2.44, 0.775), ha='center', fontsize=8.6, color='#55606b')
for s in ('top', 'right'):
    axA.spines[s].set_visible(False)
axA.grid(axis='y', color='#e3e8ec', linewidth=.8, zorder=0)
axA.set_axisbelow(True)

# ---- Panel B: the paired contrast, same three publications, both splits ----
pv = [paired['random']['mean'], paired['scaffold']['mean']]
bx = [0, 0.95]
axB.bar(bx, pv, width=0.62, color=[REAL, '#8fa9c0'], edgecolor='#33414d',
        linewidth=.7, zorder=2)
for x, v in zip(bx, pv):
    axB.annotate(f'{v:+.4f}', (x, v), textcoords='offset points', xytext=(0, 6),
                 ha='center', fontsize=10, fontweight='bold', color='#1b3a57', zorder=5)

drop = (pv[0] - pv[1]) / pv[0] * 100.0
axB.annotate('', xy=(0.95, pv[1] + 0.165), xytext=(0, pv[0] + 0.125),
             arrowprops=dict(arrowstyle='->', color='#8c3b3b', linewidth=1.4))
axB.annotate(f'ranking falls {drop:.0f}%\nsame direction in 3 of 3\npaired p = {pB:.3f} (n = 3, n.s.)',
             (0.475, pv[0] + 0.205), ha='center', fontsize=9.0, color='#8c3b3b',
             fontweight='bold')

axB.axhline(0, color='#55606b', linewidth=.9, zorder=3)
axB.set_xticks(bx)
axB.set_xticklabels(['random\ncompound split', 'Murcko-core\nseparated'], fontsize=9.5)
axB.set_ylim(-0.30, 0.86)
axB.set_title('B. Same 3 publications, both splits', fontsize=10.5,
              fontweight='bold', loc='left')
for s in ('top', 'right'):
    axB.spines[s].set_visible(False)
axB.grid(axis='y', color='#e3e8ec', linewidth=.8, zorder=0)
axB.set_axisbelow(True)

fig.text(0.008, 0.052,
         'Same laboratory, assay, compounds and model grid in both panels; only the split changes. 5-fold CV with pooled',
         fontsize=7.6, color='#55606b')
fig.text(0.008, 0.028,
         'out-of-fold predictions, inner 3-fold selection, 6 seeds, each with a scrambled-label twin. Tests are paired across',
         fontsize=7.6, color='#55606b')
fig.text(0.008, 0.004,
         'publications, not across the 36 fits per publication. Source: frozen stage23_summary.json. Nothing refitted.',
         fontsize=7.6, color='#55606b')

fig.tight_layout(rect=(0, 0.095, 1, 1))
for name in OUT_NAMES:
    fig.savefig(HERE / name, dpi=200)
print('wrote', [str(HERE / n) for n in OUT_NAMES])
