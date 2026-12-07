"""Regime (3) for the QBIO460 COX-2 negative: does ML work INSIDE a single publication?

Regimes: (1) molecule-only separation -> the pipeline learns (established control).
(2) publication-separated + whole Murcko scaffolds held out -> chance (prior runs).
(3) THIS RUN: train and test inside one publication's own compound series, so the
assay offset is constant by construction and cross-publication error cannot contribute.
Within each qualifying publication we run BOTH a random compound split (permissive,
standard-QSAR) and a Murcko-scaffold-separated split (held-out cores, same lab, same
assay).  The gap between the two isolates scaffold transfer as the failure mode.

CPU only.  Inputs are the box copies of the MSI project files; nothing is re-embedded.
Writes only into this run's new folder; FINDINGS.md is appended after each stage.
"""
import json, os, sys, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

os.environ.setdefault('CUDA_VISIBLE_DEVICES', '-1')
warnings.filterwarnings('ignore')

from sklearn.linear_model import Ridge
from sklearn.svm import SVR
from sklearn.ensemble import RandomForestRegressor
from sklearn.preprocessing import StandardScaler

SRC = Path('/workspace/qbio460-pubeffect')          # box copies of the MSI inputs
OUT = Path('/workspace/qbio460-withinpub/2026-12-06-within-publication')
OUT.mkdir(parents=True, exist_ok=True)
FIND = OUT / 'FINDINGS.md'

SEEDS = [460, 1061, 2729, 3539, 4517, 5231]
FORBIDDEN = {20000, 70000, 75000, 80000, 85000}
assert not set(SEEDS) & FORBIDDEN
MIN_N = 20              # useful threshold for a within-publication fit
MIN_SD = 0.30           # a publication flatter than this has nothing to rank
MIN_RANGE = 1.00
MIN_SCAFFOLDS = 4       # below this a scaffold-separated split cannot honestly be made
N_FOLDS = 5
T0 = time.time()

def say(m): print(f'[{time.time()-T0:7.1f}s] {m}', flush=True)
def append(md):
    with FIND.open('a', encoding='utf-8') as fh: fh.write(md.rstrip() + '\n\n')
def dump(n, o): (OUT / n).write_text(json.dumps(o, indent=2, default=float), encoding='utf-8')

# ------------------------------------------------------------------ stage 1
frame = pd.read_csv(SRC / 'sensitivity_splits.csv')
c2 = frame[frame.target == 'COX-2'].copy()
obs = (c2.groupby(['inchikey', 'document_id'])
         .agg(pIC50=('pIC50', 'mean'), smiles=('smiles', 'first'), scaffold=('scaffold', 'first'))
         .reset_index())

rows = []
for doc, g in obs.groupby('document_id'):
    rows.append({'document_id': str(doc), 'n_compounds': int(len(g)),
                 'n_murcko_scaffolds': int(g.scaffold.nunique()),
                 'largest_scaffold_share': round(float(g.scaffold.value_counts().iloc[0] / len(g)), 3),
                 'pIC50_sd': round(float(g.pIC50.std(ddof=1)), 4) if len(g) > 1 else None,
                 'pIC50_range': round(float(g.pIC50.max() - g.pIC50.min()), 4),
                 'pIC50_min': round(float(g.pIC50.min()), 4), 'pIC50_max': round(float(g.pIC50.max()), 4)})
pubs = pd.DataFrame(rows).sort_values('n_compounds', ascending=False).reset_index(drop=True)
pubs.to_csv(OUT / 'stage1_publication_inventory.csv', index=False)

thresholds = {t: int((pubs.n_compounds >= t).sum()) for t in [15, 20, 25, 30, 40, 50]}
cand = pubs[pubs.n_compounds >= MIN_N].copy()
cand['flat_excluded'] = (cand.pIC50_sd < MIN_SD) | (cand.pIC50_range < MIN_RANGE)
qual = cand[~cand.flat_excluded].copy()
qual['scaffold_split_possible'] = qual.n_murcko_scaffolds >= MIN_SCAFFOLDS

stage1 = {'target': 'COX-2', 'publications_total': int(len(pubs)),
          'compound_publication_observations': int(len(obs)),
          'median_compounds_per_publication': float(pubs.n_compounds.median()),
          'max_compounds_in_a_publication': int(pubs.n_compounds.max()),
          'publications_at_threshold': thresholds,
          'useful_threshold_used': MIN_N,
          'flat_exclusion_rule': f'pIC50 SD < {MIN_SD} or range < {MIN_RANGE} log units',
          'candidates_at_threshold': int(len(cand)),
          'excluded_for_narrow_spread': cand[cand.flat_excluded].document_id.tolist(),
          'qualifying_publications': int(len(qual)),
          'qualifying_with_scaffold_split': int(qual.scaffold_split_possible.sum()),
          'min_distinct_scaffolds_for_scaffold_split': MIN_SCAFFOLDS,
          'detail': qual.to_dict('records')}
dump('stage1_descriptive.json', stage1)

thr_tbl = '\n'.join(f'| >= {t} compounds | {thresholds[t]} |' for t in [15, 20, 25, 30, 40, 50])
qual_tbl = '\n'.join(f"| {r.document_id} | {r.n_compounds} | {r.n_murcko_scaffolds} | "
                     f"{r.largest_scaffold_share:.2f} | {r.pIC50_sd:.3f} | {r.pIC50_range:.2f} | "
                     f"{'yes' if r.scaffold_split_possible else 'NO'} |" for r in qual.itertuples())
append(f"""# Within-publication ML — COX-2, regime (3) (2026-12-06)

Question (Kevin): does any ML work *inside* an individual split — one publication's own
compound series, where the assay offset is constant by construction and cross-publication
error cannot contribute? Regimes (1) molecule-only separation (learns) and (2) publication +
whole-scaffold separation (chance) are already established; this is the untested third.

CPU only, no GPU, nothing re-embedded. Inputs are the box copies of
`outputs/sensitivity_splits.csv` and `outputs/features.npz`. New folder; no existing result
file is touched.

## Stage 1 — compounds per publication, and what qualifies

{len(pubs)} COX-2 publications, {len(obs)} (compound, publication) observations,
median **{pubs.n_compounds.median():.0f}** compounds per publication, largest
**{pubs.n_compounds.max()}**.

| threshold | publications |
|---|---|
{thr_tbl}

The cliff is brutal and it is the headline of this stage: **no COX-2 publication contains more
than {pubs.n_compounds.max()} compounds**, so the thresholds at 40 and 50 are empty and 25 and 30
are nearly so. I therefore set the useful threshold at **{MIN_N}** compounds rather than 25 —
at 25 only {thresholds[25]} publications survive, which is too few to say anything — and I say
below how that forced a change to the evaluation design.

Flat-series exclusion: {stage1['flat_exclusion_rule']}. Excluded on that rule:
{', '.join(stage1['excluded_for_narrow_spread']) if stage1['excluded_for_narrow_spread'] else 'none'}.

**{len(qual)} publications qualify**, {int(qual.scaffold_split_possible.sum())} of them with
enough distinct Murcko cores (>= {MIN_SCAFFOLDS}) to support a scaffold-separated split:

| publication | compounds | Murcko scaffolds | largest core share | pIC50 SD | pIC50 range | scaffold split? |
|---|---|---|---|---|---|---|
{qual_tbl}

**Design change forced by the cliff, stated plainly.** A publication of 20-32 compounds cannot
support an honest single train/validation/test partition: 60/20/20 leaves a test set of 4-6
compounds, and a Spearman over five compounds is not a result — the brief says so and I agree.
Instead each publication is evaluated by **{N_FOLDS}-fold cross-validation with pooled
out-of-fold predictions**, so the rank correlation is computed over *all* of that publication's
compounds rather than a handful, with hyperparameters chosen by an inner 3-fold on each outer
training fold only. Test compounds are never seen in selection. This is a deviation from a
single held-out split and it is the only way to get a non-trivial n at this scale.

Files: `stage1_descriptive.json`, `stage1_publication_inventory.csv`.""")
say(f'stage 1 written: {len(qual)} qualifying publications, {int(qual.scaffold_split_possible.sum())} scaffold-capable')

if len(qual) == 0:
    append('## Stopped at stage 1\n\nNo publication qualifies. That is the complete answer: the '
           'COX-2 corpus has no single-assay series large enough to fit and test a model inside.')
    say('STOP: nothing qualifies'); sys.exit(0)

# ------------------------------------------------------------------ features
feat = np.load(SRC / 'features.npz', allow_pickle=True)
idx = {k: i for i, k in enumerate(feat['inchikeys'].tolist())}
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.ML.Descriptors import MoleculeDescriptors
RDLogger.DisableLog('rdApp.*')
_names = [d[0] for d in Descriptors._descList]
_calc = MoleculeDescriptors.MolecularDescriptorCalculator(_names)
_dc = {}
def desc(s):
    if s not in _dc:
        d = np.array(_calc.CalcDescriptors(Chem.MolFromSmiles(s)), dtype=np.float64)
        d[~np.isfinite(d)] = np.nan; _dc[s] = d
    return _dc[s]

def pub_data(doc):
    g = obs[obs.document_id == doc].sort_values('inchikey').reset_index(drop=True)
    r = [idx[k] for k in g.inchikey]
    return g, {'morgan': feat['morgan'][r].astype(np.float64),
               'rdkit2d_raw': np.vstack([desc(s) for s in g.smiles])}

def std_rdkit(raw, tr):
    med = np.nanmedian(raw[tr], axis=0); med[~np.isfinite(med)] = 0.0
    f = np.where(np.isfinite(raw), raw, med)
    sd0 = f[tr].std(axis=0); f = f[:, sd0 > 0]
    if f.shape[1] == 0: return None
    mu = f[tr].mean(axis=0); sd = f[tr].std(axis=0); sd[sd == 0] = 1.0
    return (f - mu) / sd

# ------------------------------------------------------------------ folds
def random_folds(n, seed, k=N_FOLDS):
    rng = np.random.default_rng(seed)
    o = rng.permutation(n)
    return [np.isin(np.arange(n), o[i::k]) for i in range(k)]

def scaffold_folds(scaf, seed, k=N_FOLDS):
    """assign whole Murcko cores to folds, largest first into the emptiest fold"""
    rng = np.random.default_rng(seed)
    groups = {}
    for i, s in enumerate(scaf): groups.setdefault(s, []).append(i)
    items = list(groups.items()); rng.shuffle(items)
    items.sort(key=lambda x: -len(x[1]))
    k = min(k, len(items))
    buckets = [[] for _ in range(k)]
    for _, ix in items:
        buckets[int(np.argmin([len(b) for b in buckets]))].extend(ix)
    n = len(scaf)
    return [np.isin(np.arange(n), b) for b in buckets if len(b) > 0]

GRID = {
    'ridge': [(f'alpha={a}', lambda a=a: Ridge(alpha=a)) for a in [0.1, 1, 10, 100]],
    'random_forest': [('n=100,depth=None', lambda s=0: RandomForestRegressor(
        n_estimators=100, min_samples_leaf=2, max_features=0.5, random_state=s, n_jobs=-1))],
    'svr_rbf': [(f'C={c},g={gm}', lambda c=c, gm=gm: SVR(C=c, gamma=gm)) for c in [1, 10] for gm in ['scale', 0.01]],
}
REPS = ['morgan', 'rdkit2d_std']

def build_X(rep, raw, tr):
    if rep == 'morgan': return raw['morgan']
    return std_rdkit(raw['rdkit2d_raw'], tr)

def fit_predict(mk, X, tr, te, y, dense):
    Xtr, Xte = X[tr], X[te]
    sc = StandardScaler(with_mean=bool(dense)).fit(Xtr)
    Xtr, Xte = sc.transform(Xtr), sc.transform(Xte)
    m = mk(); m.fit(Xtr, y[tr]); return m.predict(Xte)

def run_pub(doc, g, raw, y, scaf, split_kind, seed, scramble=False):
    n = len(y)
    folds = random_folds(n, seed) if split_kind == 'random' else scaffold_folds(scaf, seed)
    if len(folds) < 3: return None
    out = {}
    base_oof = np.zeros(n)
    for rep in REPS:
        for mname, cands in GRID.items():
            oof = np.full(n, np.nan); inner_scores = []
            ok = True
            for te in folds:
                tr = ~te
                if tr.sum() < 6 or te.sum() < 2: ok = False; break
                X = build_X(rep, raw, tr)
                if X is None: ok = False; break
                dense = rep != 'morgan'
                yy = y.copy()
                if scramble:
                    ti = np.flatnonzero(tr)
                    rs = np.random.default_rng(seed * 7919 + int(te.sum()))
                    yy[ti] = yy[rs.permutation(ti)]
                # inner selection on training fold only
                best = None
                if len(cands) == 1:
                    best = cands[0]
                else:
                    inner = random_folds(int(tr.sum()), seed + 17, k=3)
                    tri = np.flatnonzero(tr)
                    for label, mk in cands:
                        preds, truth = [], []
                        for im in inner:
                            itr, ite = tri[~im], tri[im]
                            if len(itr) < 4 or len(ite) < 2: continue
                            mm = np.zeros(n, bool); mm[itr] = True
                            tt = np.zeros(n, bool); tt[ite] = True
                            try:
                                p = fit_predict(mk, X, mm, tt, yy, dense)
                            except Exception:
                                continue
                            preds.extend(p); truth.extend(yy[ite])
                        if len(preds) < 5 or len(set(np.round(preds, 10))) <= 1: continue
                        s = stats.spearmanr(truth, preds).statistic
                        if not np.isfinite(s): continue
                        if best is None or s > best[0]: best = (s, label, mk)
                    if best is None: best = (np.nan,) + cands[0]
                    inner_scores.append(best[0])
                    best = best[1:]
                label, mk = best
                try:
                    oof[te] = fit_predict(mk, X, tr, te, yy, dense)
                except Exception:
                    ok = False; break
                base_oof[te] = np.mean(yy[tr])
            if not ok or np.isnan(oof).any(): continue
            if len(set(np.round(oof, 10))) <= 1: continue
            sp = float(stats.spearmanr(y, oof).statistic)
            out[(rep, mname)] = {
                'representation': rep, 'model': mname,
                'spearman_oof': round(sp, 4) if np.isfinite(sp) else None,
                'rmse_oof': round(float(np.sqrt(np.mean((y - oof) ** 2))), 4),
                'rmse_within_pub_mean_baseline': round(float(np.sqrt(np.mean((y - base_oof) ** 2))), 4),
                'inner_val_spearman_mean': round(float(np.nanmean(inner_scores)), 4) if inner_scores else None,
                'n_compounds': int(n), 'n_folds': len(folds),
                'min_fold_test_n': int(min(f.sum() for f in folds)),
            }
    return out

# ------------------------------------------------------------------ stages 2-3
records = []
t_budget = 1900
for r in qual.itertuples():
    doc = r.document_id
    g, raw = pub_data(doc)
    y = g.pIC50.to_numpy(); scaf = g.scaffold.to_numpy()
    kinds = ['random'] + (['scaffold'] if r.scaffold_split_possible else [])
    for kind in kinds:
        for seed in SEEDS:
            for scram in [False, True]:
                res = run_pub(doc, g, raw, y, scaf, kind, seed, scramble=scram)
                if not res: continue
                for v in res.values():
                    rec = dict(v, document_id=doc, split_kind=kind, seed=seed,
                               scrambled=scram, n_scaffolds=int(r.n_murcko_scaffolds),
                               beat_mean_baseline=bool(v['rmse_oof'] < v['rmse_within_pub_mean_baseline']))
                    records.append(rec)
    say(f'  {doc}: n={r.n_compounds} scaffolds={r.n_murcko_scaffolds} -> {len(records)} records so far')
    pd.DataFrame(records).to_csv(OUT / 'stage23_records.csv', index=False)
    if time.time() - T0 > t_budget:
        say('TIME BUDGET reached, stopping the sweep early'); break

df = pd.DataFrame(records)
df.to_csv(OUT / 'stage23_records.csv', index=False)
dump('stage23_records_meta.json', {'n_records': int(len(df)),
     'publications_run': sorted(df.document_id.unique().tolist()),
     'seeds': SEEDS, 'forbidden_seeds_avoided': sorted(FORBIDDEN),
     'representations': REPS, 'models': list(GRID), 'folds': N_FOLDS,
     'elapsed_s': round(time.time() - T0, 1)})
say(f'sweep done: {len(df)} records')
