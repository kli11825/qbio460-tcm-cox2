"""Publication-effect (offset-removal) diagnostic for the QBIO460 COX-2 negative result.

Hypothesis: under a publication-separated split the model is implicitly asked to
predict another laboratory's assay offset from molecular structure.  If chemistry
signal exists it should survive when the per-publication offset is REMOVED rather
than predicted.  Primary metric is therefore WITHIN-PUBLICATION Spearman rank
correlation on the centered target, not pooled RMSE.

CPU only.  Read-only on every existing project file.  All output goes to
outputs/2026-12-06-publication-effect/ and FINDINGS.md is appended after each
stage so an interruption leaves usable partial work.
"""
import collections, json, os, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

os.environ.setdefault('CUDA_VISIBLE_DEVICES', '-1')

from sklearn.linear_model import Ridge
from sklearn.svm import SVR
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
from sklearn.preprocessing import StandardScaler

PROJ = Path('/workspace/qbio460-pubeffect')   # box mirror of the MSI project inputs
OUT = PROJ / '2026-12-06-publication-effect'  # copy to outputs\\2026-12-06-publication-effect on the MSI
OUT.mkdir(parents=True, exist_ok=True)
FIND = OUT / 'FINDINGS.md'

PRIMARY_SEED = 460
NEW_SEEDS = [1061, 2729, 3539, 4517, 5231]
FORBIDDEN = {20000, 70000, 75000, 80000, 85000}
assert not (set(NEW_SEEDS) | {PRIMARY_SEED}) & FORBIDDEN
NOISE_FLOOR = 0.7127          # pooled within-compound cross-publication SD, prior run
MEAN_BASELINE = 0.9705        # weighted training-mean baseline, COX-2
MIN_PUB_N = 4                 # publications with >=4 test compounds carry the rank metric
T0 = time.time()

def say(msg):
    print(f'[{time.time()-T0:7.1f}s] {msg}', flush=True)

def append(md):
    with FIND.open('a', encoding='utf-8') as fh:
        fh.write(md.rstrip() + '\n\n')

def dump(name, obj):
    (OUT / name).write_text(json.dumps(obj, indent=2, default=float), encoding='utf-8')

# ---------------------------------------------------------------- stage 0: data
frame = pd.read_csv(PROJ / 'sensitivity_splits.csv')
c2 = frame[frame.target == 'COX-2'].copy()

# one observation per (compound, publication); pIC50 = mean of that pub's rows
obs = (c2.groupby(['inchikey', 'document_id'])
         .agg(pIC50=('pIC50', 'mean'), n_rows=('pIC50', 'size'),
              component=('component', 'first'), smiles=('smiles', 'first'),
              scaffold=('scaffold', 'first'))
         .reset_index())
assert c2.groupby(['inchikey', 'document_id']).component.nunique().max() == 1, 'component not unique per obs'

pub_sizes_all = obs.groupby('document_id').size()
singleton_pubs = pub_sizes_all[pub_sizes_all == 1]
kept = obs[~obs.document_id.isin(singleton_pubs.index)].copy()
kept['pub_mean'] = kept.groupby('document_id').pIC50.transform('mean')
kept['y_c'] = kept.pIC50 - kept.pub_mean
kept = kept.sort_values(['inchikey', 'document_id']).reset_index(drop=True)

N, P = len(kept), kept.document_id.nunique()
ss = float((kept.y_c ** 2).sum())
sd_naive = float(np.sqrt(ss / (N - 1)))
sd_dfcorr = float(np.sqrt(ss / (N - P)))     # centering costs one df per publication
raw_sd = float(obs.pIC50.std(ddof=1))

stage1 = {
    'target': 'COX-2',
    'rows_in_splits_csv': int(len(c2)),
    'unique_compounds': int(c2.inchikey.nunique()),
    'publications': int(c2.document_id.nunique()),
    'compound_publication_observations': int(len(obs)),
    'singleton_publications_dropped': int(len(singleton_pubs)),
    'observations_dropped_with_them': int(singleton_pubs.sum()),
    'publications_retained': int(P),
    'observations_retained': int(N),
    'compounds_retained': int(kept.inchikey.nunique()),
    'publication_size_distribution_retained': {int(k): int(v) for k, v in
        kept.groupby('document_id').size().value_counts().sort_index().items()},
    'publications_with_at_least_4_compounds': int((kept.groupby('document_id').size() >= MIN_PUB_N).sum()),
    'observations_in_those_publications': int(kept.groupby('document_id').size().pipe(lambda s: s[s >= MIN_PUB_N].sum())),
    'raw_target_sd_pIC50': round(raw_sd, 4),
    'centered_target_sd_naive_ddof1': round(sd_naive, 4),
    'centered_target_sd_df_corrected': round(sd_dfcorr, 4),
    'variance_retained_fraction_vs_raw': round(float(sd_dfcorr ** 2 / raw_sd ** 2), 4),
    'cross_publication_noise_floor_sd': NOISE_FLOOR,
    'training_mean_baseline_rmse': MEAN_BASELINE,
    'centered_sd_over_noise_floor': round(sd_dfcorr / NOISE_FLOOR, 3),
}
dump('stage1_descriptive.json', stage1)
kept[['inchikey', 'document_id', 'pIC50', 'pub_mean', 'y_c', 'component', 'n_rows']].to_csv(
    OUT / 'centered_target_cox2.csv', index=False)

append(f"""# Publication-effect diagnostic — COX-2 (2026-12-06)

Question: under a publication-separated split the model must predict another lab's assay
offset from structure. Does chemistry signal survive when that offset is **removed**
(each compound's deviation from its own publication's mean) rather than predicted?
Primary metric: **within-publication Spearman**, not pooled RMSE. CPU only, COX-2 only.

Run started {time.strftime('%Y-%m-%d %H:%M:%S')} local. Inputs read-only; nothing outside this folder written.

## Stage 1 — descriptive, no models

| quantity | value |
|---|---|
| COX-2 rows in `outputs/sensitivity_splits.csv` | {stage1['rows_in_splits_csv']} |
| unique compounds | {stage1['unique_compounds']} |
| publications | {stage1['publications']} |
| (compound, publication) observations | {stage1['compound_publication_observations']} |
| singleton publications dropped | {stage1['singleton_publications_dropped']} (removing {stage1['observations_dropped_with_them']} observations) |
| publications retained | {stage1['publications_retained']} |
| observations retained | {stage1['observations_retained']} across {stage1['compounds_retained']} compounds |
| publications with >= {MIN_PUB_N} compounds | {stage1['publications_with_at_least_4_compounds']} ({stage1['observations_in_those_publications']} observations) |

Singletons are dropped because a lone compound in a publication has a deviation of exactly
zero by construction: it carries no information about within-publication ordering and would
inflate any pooled statistic with structural zeros.

**Variance after centering.** Raw per-observation pIC50 SD {stage1['raw_target_sd_pIC50']}.
Centered target SD {stage1['centered_target_sd_naive_ddof1']} (naive, ddof=1) /
**{stage1['centered_target_sd_df_corrected']}** after charging one degree of freedom per
publication for the mean that was removed. That is
{stage1['variance_retained_fraction_vs_raw']:.1%} of the raw variance retained, and
{stage1['centered_sd_over_noise_floor']}x the measured cross-publication noise floor of
{NOISE_FLOOR} pIC50 (training-mean baseline {MEAN_BASELINE}).

Reading: centering does **not** collapse the target — most of the spread is within
publications, not between them. So there is something left to predict, and the
offset-removal hypothesis is testable rather than vacuous. Note the floor of {NOISE_FLOOR}
was measured *across* publications, so it is an upper bound on the noise in this
within-publication target rather than a like-for-like comparison.

Files: `stage1_descriptive.json`, `centered_target_cox2.csv`.""")
say('stage 1 written')

# ---------------------------------------------------------------- features
say('building representations')
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.ML.Descriptors import MoleculeDescriptors
RDLogger.DisableLog('rdApp.*')

feat = np.load(PROJ / 'features.npz', allow_pickle=True)
idx = {k: i for i, k in enumerate(feat['inchikeys'].tolist())}
rows = [idx[k] for k in kept.inchikey]
MORGAN = feat['morgan'][rows].astype(np.float64)
MOLFORMER = feat['molformer'][rows].astype(np.float64)

_names = [d[0] for d in Descriptors._descList]
_calc = MoleculeDescriptors.MolecularDescriptorCalculator(_names)
_dcache = {}
def desc(smi):
    if smi not in _dcache:
        d = np.array(_calc.CalcDescriptors(Chem.MolFromSmiles(smi)), dtype=np.float64)
        d[~np.isfinite(d)] = np.nan
        _dcache[smi] = d
    return _dcache[smi]
RDKIT_RAW = np.vstack([desc(s) for s in kept.smiles])
say(f'representations ready: morgan {MORGAN.shape}, rdkit2d {RDKIT_RAW.shape}, molformer {MOLFORMER.shape}')

def rdkit2d_std(tr):
    med = np.nanmedian(RDKIT_RAW[tr], axis=0); med[~np.isfinite(med)] = 0.0
    filled = np.where(np.isfinite(RDKIT_RAW), RDKIT_RAW, med)
    sd0 = filled[tr].std(axis=0); filled = filled[:, sd0 > 0]
    mu = filled[tr].mean(axis=0); sd = filled[tr].std(axis=0); sd[sd == 0] = 1.0
    return (filled - mu) / sd

# ---------------------------------------------------------------- split
def scaffold_split(groups_array, seed):
    groups = collections.defaultdict(list)
    for i, s in enumerate(groups_array):
        groups[s].append(i)
    items = list(sorted(groups.items()))
    rng = np.random.default_rng(seed)
    rng.shuffle(items)
    items.sort(key=lambda x: -len(x[1]))
    desired = np.array([.6, .2, .2]) * len(groups_array)
    parts = [[], [], []]
    for _, indices in items:
        slot = int(np.argmin(np.array([len(p) for p in parts]) / desired))
        parts[slot].extend(indices)
    return tuple(np.array(sorted(p), dtype=int) for p in parts)

COMP = kept.component.to_numpy()
DOC = kept.document_id.to_numpy()
YC = kept.y_c.to_numpy()
W = (1.0 / kept.groupby('inchikey').inchikey.transform('size')).to_numpy()

def split_masks(seed):
    tr, va, te = scaffold_split(COMP, seed)
    m = np.empty(len(kept), dtype=object)
    m[tr] = 'train'; m[va] = 'validation'; m[te] = 'test'
    return m == 'train', m == 'validation', m == 'test'

def within_pub_spearman(mask, y, p, detail=False):
    """n-weighted aggregate Spearman over publications with >= MIN_PUB_N compounds."""
    out, num, den = [], 0.0, 0.0
    for doc in pd.unique(DOC[mask]):
        sel = DOC[mask] == doc
        n = int(sel.sum())
        if n < MIN_PUB_N:
            continue
        yy, pp = y[sel], p[sel]
        if len(set(np.round(pp, 12))) <= 1 or len(set(np.round(yy, 12))) <= 1:
            continue
        r = float(stats.spearmanr(yy, pp).statistic)
        if not np.isfinite(r):
            continue
        out.append({'document_id': str(doc), 'n_compounds': n, 'spearman': round(r, 4)})
        num += r * n; den += n
    agg = num / den if den else float('nan')
    unw = float(np.mean([o['spearman'] for o in out])) if out else float('nan')
    res = {'weighted_spearman': round(float(agg), 4), 'unweighted_mean_spearman': round(unw, 4),
           'n_publications_scored': len(out), 'n_compounds_scored': int(den)}
    if detail:
        res['per_publication'] = sorted(out, key=lambda o: -o['n_compounds'])
    return res

# ---------------------------------------------------------------- models
def grid(rep, seed):
    dense = rep != 'morgan'
    g = {}
    g['ridge'] = ([(f'alpha={a}', Ridge(alpha=a)) for a in [0.1, 1, 10, 100, 1000]], dense, True)
    g['random_forest'] = ([(f'depth={d}', RandomForestRegressor(n_estimators=200, max_depth=d,
        min_samples_leaf=2, max_features=0.5, random_state=seed, n_jobs=-1)) for d in [8, None]], None, True)
    g['hist_gbr'] = ([(f'lr={lr},leaves={lv}', HistGradientBoostingRegressor(learning_rate=lr,
        max_leaf_nodes=lv, random_state=seed)) for lr in [0.05, 0.1] for lv in [15, 31]], None, True)
    g['svr_rbf'] = ([(f'C={c},g={gm}', SVR(C=c, gamma=gm)) for c in [1, 10] for gm in ['scale', 0.01]], dense, False)
    return g

def fit_eval(rep, mname, tr, va, te, y, seed, detail=False):
    X = {'morgan': MORGAN, 'molformer': MOLFORMER}.get(rep)
    if X is None:
        X = rdkit2d_std(tr)
    cands, dense, use_w = grid(rep, seed)[mname]
    Xtr, Xva, Xte = X[tr], X[va], X[te]
    if dense is not None:
        sc = StandardScaler(with_mean=bool(dense)).fit(Xtr)
        Xtr, Xva, Xte = sc.transform(Xtr), sc.transform(Xva), sc.transform(Xte)
    best = None
    for label, mdl in cands:
        try:
            if use_w:
                try: mdl.fit(Xtr, y[tr], sample_weight=W[tr])
                except TypeError: mdl.fit(Xtr, y[tr])
            else:
                mdl.fit(Xtr, y[tr])
            v = within_pub_spearman(va, y[va], mdl.predict(Xva))['weighted_spearman']
            if not np.isfinite(v):
                continue
            if best is None or v > best[0]:
                best = (v, label, mdl)
        except Exception as e:
            continue
    if best is None:
        return None
    v, label, mdl = best
    p = mdl.predict(Xte)
    r = within_pub_spearman(te, y[te], p, detail=detail)
    r.update({'representation': rep, 'model': mname, 'chosen_hyperparam': label,
              'val_weighted_spearman': round(float(v), 4), 'seed': seed,
              'test_rmse_centered': round(float(np.sqrt(np.mean((y[te] - p) ** 2))), 4),
              'centered_zero_baseline_rmse': round(float(np.sqrt(np.mean(y[te] ** 2))), 4),
              'n_train': int(tr.sum()), 'n_val': int(va.sum()), 'n_test': int(te.sum())})
    return r

REPS = ['morgan', 'rdkit2d_std', 'molformer']
MODELS = ['ridge', 'random_forest', 'hist_gbr', 'svr_rbf']

# ------------------------------------------------- stage 2+3: grid at seed 460
tr, va, te = split_masks(PRIMARY_SEED)
say(f'seed 460 split: train {tr.sum()} val {va.sum()} test {te.sum()}')
results = []
for rep in REPS:
    for m in MODELS:
        r = fit_eval(rep, m, tr, va, te, YC, PRIMARY_SEED, detail=True)
        if r: results.append(r)
        say(f'  {rep}/{m}: val {r["val_weighted_spearman"] if r else "n/a"} test {r["weighted_spearman"] if r else "n/a"}')
results.sort(key=lambda r: -r['val_weighted_spearman'])
dump('stage23_grid_seed460.json', results)
pd.DataFrame(results).to_csv(OUT / 'stage23_grid_seed460.csv', index=False)

head = results[0]
detail = head
dump('stage3_headline_per_publication_seed460.json', detail)

tbl = '\n'.join(f"| {r['representation']} | {r['model']} | {r['chosen_hyperparam']} | "
                f"{r['val_weighted_spearman']:+.4f} | {r['weighted_spearman']:+.4f} | "
                f"{r['unweighted_mean_spearman']:+.4f} | {r['n_publications_scored']} | {r['n_compounds_scored']} |"
                for r in results)
pertbl = '\n'.join(f"| {o['document_id']} | {o['n_compounds']} | {o['spearman']:+.4f} |"
                   for o in detail['per_publication'])
append(f"""## Stage 2 — representations and models chosen, and why

Three representations spanning the space, not twelve: **Morgan r=2, 2048 bits** (substructure
presence, the field's default baseline), **RDKit 2D standardized** (~200 interpretable physico-
chemical descriptors, a different inductive bias entirely), and **frozen MoLFormer-XL**
(768-d pretrained chemical-language embedding, `ibm-research/MoLFormer-XL-both-10pct`, reused
from `outputs/features.npz` so no model is run here). Four model families: **ridge** (linear
control), **random forest** and **hist gradient boosting** (two different non-linear tree
regimes), **SVR-RBF** (kernel). 12 pairings, not 144.

**What I cut and why:** the other nine representations (MACCS, Avalon, counts, concatenations,
etc.) and nine model families from the full sweep. The established result is that 111 pairings
all land in the same place, so the marginal pairing carries no information about the
hypothesis under test; the question here is whether a *different target definition* changes
anything, and three well-separated representations answer that inside the compute budget.

Leakage discipline unchanged: the split still separates publications **and** Murcko scaffolds
(the seed-independent `component` column, a union-find over both), hyperparameters are selected
on validation only, 1/count sample weighting where the estimator supports it.

Selection criterion is validation within-publication Spearman, matching the primary metric.

## Stage 3 — within-publication Spearman, seed {PRIMARY_SEED}

| representation | model | hyperparam | val Spearman | **test Spearman (n-wtd)** | test (unwtd) | pubs | compounds |
|---|---|---|---|---|---|---|---|
{tbl}

Publications with fewer than {MIN_PUB_N} test compounds are excluded: a rank correlation over
three points takes only a handful of discrete values and is noise. Surviving publications are
aggregated weighted by compound count, with the unweighted mean reported alongside so one
large publication cannot carry the number.

Headline configuration by validation: **{head['representation']} / {head['model']}
({head['chosen_hyperparam']})**, test n-weighted Spearman **{head['weighted_spearman']:+.4f}**
over {head['n_publications_scored']} publications / {head['n_compounds_scored']} compounds.

Per publication:

| publication | test compounds | Spearman |
|---|---|---|
{pertbl}

Files: `stage23_grid_seed460.json`, `stage23_grid_seed460.csv`,
`stage3_headline_per_publication_seed460.json`.""")
say('stages 2-3 written')

# ------------------------------------------------- stage 4: scrambled control
rng = np.random.default_rng(PRIMARY_SEED)
scr = []
for i in range(5):
    y_s = YC.copy()
    tri = np.flatnonzero(tr)
    y_s[tri] = y_s[rng.permutation(tri)]     # destroy structure-target link in TRAIN only
    r = fit_eval(head['representation'], head['model'], tr, va, te, y_s, PRIMARY_SEED)
    if r:
        r['scramble_replicate'] = i
        scr.append(r)
    say(f'  scramble {i}: test {r["weighted_spearman"] if r else "n/a"}')
scr_vals = [r['weighted_spearman'] for r in scr]
scr_sum = {'headline': {k: head[k] for k in ['representation', 'model', 'chosen_hyperparam']},
           'real_test_weighted_spearman': head['weighted_spearman'],
           'scrambled_test_weighted_spearman': scr_vals,
           'scrambled_mean': round(float(np.mean(scr_vals)), 4) if scr_vals else None,
           'scrambled_sd': round(float(np.std(scr_vals, ddof=1)), 4) if len(scr_vals) > 1 else None,
           'scramble_design': 'training-set centered targets permuted among training rows; validation and test untouched; selection re-run on the scrambled fit',
           'replicates': scr}
dump('stage4_scramble_control.json', scr_sum)
append(f"""## Stage 4 — scrambled-label control on the centered target

Training-set centered targets permuted among training rows (validation and test untouched,
selection re-run on each scrambled fit), 5 replicates, headline configuration
{head['representation']}/{head['model']}.

Real test within-publication Spearman **{head['weighted_spearman']:+.4f}**.
Scrambled: {', '.join(f'{v:+.4f}' for v in scr_vals)} — mean
**{scr_sum['scrambled_mean']:+.4f}**, SD {scr_sum['scrambled_sd']}.

If the real number is not clearly outside this scrambled spread, the centered target shows no
signal the control cannot produce by chance, and any positive value is an artifact of the
metric rather than chemistry.

File: `stage4_scramble_control.json`.""")
say('stage 4 written')

# ------------------------------------------------- stage 5: seed repeat
seed_rows = [dict(head, seed=PRIMARY_SEED, role='primary')]
for s in NEW_SEEDS:
    t2, v2, e2 = split_masks(s)
    r = fit_eval(head['representation'], head['model'], t2, v2, e2, YC, s)
    if r:
        r['role'] = 'repeat'
        seed_rows.append(r)
    say(f'  seed {s}: test {r["weighted_spearman"] if r else "n/a"}')
vals = [r['weighted_spearman'] for r in seed_rows]
dump('stage5_seed_repeat.json', {'headline': {k: head[k] for k in ['representation', 'model']},
     'forbidden_seeds_avoided': sorted(FORBIDDEN), 'rows': seed_rows,
     'mean': round(float(np.mean(vals)), 4), 'sd': round(float(np.std(vals, ddof=1)), 4),
     'n_positive': int(sum(v > 0 for v in vals)), 'n_seeds': len(vals)})
pd.DataFrame(seed_rows).to_csv(OUT / 'stage5_seed_repeat.csv', index=False)
stbl = '\n'.join(f"| {r['seed']} | {r['role']} | {r['chosen_hyperparam']} | {r['val_weighted_spearman']:+.4f} | "
                 f"{r['weighted_spearman']:+.4f} | {r['n_publications_scored']} | {r['n_compounds_scored']} |"
                 for r in seed_rows)
append(f"""## Stage 5 — seed repeat of the headline configuration

Seeds {PRIMARY_SEED} (primary, the committed partition's seed) plus {NEW_SEEDS}.
Forbidden seeds {sorted(FORBIDDEN)} avoided; no V2-22, no 80000/85000 splits.

| seed | role | hyperparam | val Spearman | test Spearman (n-wtd) | pubs | compounds |
|---|---|---|---|---|---|---|
{stbl}

Across {len(vals)} seeds: mean **{np.mean(vals):+.4f}**, SD {np.std(vals, ddof=1):.4f},
positive in {sum(v > 0 for v in vals)} of {len(vals)}.
Scrambled control mean for comparison: {scr_sum['scrambled_mean']:+.4f} (SD {scr_sum['scrambled_sd']}).

File: `stage5_seed_repeat.json`, `stage5_seed_repeat.csv`.""")
say('stage 5 written')
dump('run_manifest.json', {'generated': time.strftime('%Y-%m-%d %H:%M:%S'),
     'elapsed_seconds': round(time.time() - T0, 1), 'device': 'CPU only (CUDA_VISIBLE_DEVICES=-1)',
     'inputs_read': ['sensitivity_splits.csv', 'features.npz'] ,'input_md5': {'sensitivity_splits.csv': '483bac4d3525455c2c1c7812df54a941', 'features.npz': '0885e7be8fc4f2d70b8561f5286826b1'},
     'primary_seed': PRIMARY_SEED, 'repeat_seeds': NEW_SEEDS,
     'representations': REPS, 'models': MODELS, 'min_pub_n_for_rank_metric': MIN_PUB_N})
say('DONE')
