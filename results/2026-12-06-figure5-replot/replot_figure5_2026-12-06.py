"""Regenerate Figure 5 (docking score vs measured COX-2 potency) with a bottom
margin large enough that the source note no longer collides with the x-axis
label and tick labels.

Same data, same statistics, same house chart style as build_paper_figures.py.
Nothing is refitted: the Spearman value is read from the frozen
outputs/2026-12-03-docking/results.json and re-verified against the CSV.

The historical figure at outputs/2026-12-03-docking/docking_vs_pIC50.png is NOT
modified. The corrected figure is written here and into .codex-paper-build/figures.
"""
import csv, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)

rows = list(csv.DictReader(open(HERE / 'curated_merged.csv', encoding='utf-8')))
res = json.loads((HERE / 'docking_results.json').read_text(encoding='utf-8'))

vina = np.array([float(r['vina_kcal']) for r in rows])
pic = np.array([float(r['pIC50']) for r in rows])
keep = vina < 0                      # drop the 2 out-of-box positive scores
v, p = vina[keep], pic[keep]
assert keep.sum() == res['curated_n_for_correlation'] == 298, keep.sum()

rho = stats.spearmanr(-v, p).statistic
frozen = res['correlations_vs_measured_pIC50']['neg_vina_kcal']['spearman']
assert abs(rho - frozen) < 1e-9, (rho, frozen)
npub = res['distinct_publications']; nscaf = res['distinct_murcko_scaffolds']

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.titlesize': 9.5,
                     'axes.labelsize': 9, 'xtick.labelsize': 8, 'ytick.labelsize': 8.5,
                     'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 220})
blue = '#244a64'

fig, ax = plt.subplots(figsize=(6.9, 4.5))
# explicit margins: bottom is sized for the axis label AND a two-line source note
fig.subplots_adjust(left=.105, right=.975, top=.925, bottom=.255)

ax.scatter(v, p, s=20, c=blue, alpha=.62, edgecolor='none')
ax.set_xlabel('AutoDock Vina score (kcal/mol, lower = stronger predicted binding)')
ax.set_ylabel('Measured pIC50 (higher = more potent)')
ax.set_title('Docking score vs measured COX-2 potency (curated set)')
ax.grid(alpha=.13)
ax.annotate(f'Spearman(\u2212Vina, pIC50) = {rho:.3f}\n'
            f'n={len(v)}, {npub} publications, {nscaf} scaffolds\n'
            'No meaningful correlation',
            xy=(.025, .975), xycoords='axes fraction', va='top', ha='left', fontsize=8.5,
            bbox={'boxstyle': 'square,pad=0.32', 'facecolor': 'white',
                  'edgecolor': 'none', 'alpha': .82})

fig.text(.105, .085,
         '3LN1 chain A, celecoxib site, 22 \u00c5 box; exhaustiveness 16, seed 42. '
         '2 out-of-box positive scores excluded.',
         fontsize=7.6, color='.35', ha='left')
fig.text(.105, .042,
         'Docking score is fit to the pocket, not measured potency. '
         'Source: frozen outputs/2026-12-03-docking/results.json.',
         fontsize=7.6, color='.35', ha='left')

fig.savefig(OUT / 'docking_vs_pIC50.png', facecolor='white')
plt.close(fig)
print(f'spearman reproduced: {rho:.6f} (frozen {frozen:.6f})')
print('wrote', OUT / 'docking_vs_pIC50.png')
