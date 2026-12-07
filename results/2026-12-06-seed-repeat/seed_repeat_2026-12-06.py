"""Five-seed repeat of the publication+scaffold split for the QBIO460 COX ML negative.

Re-runs a deliberately chosen representative subset of the 2026-12-03 sweep
configurations under five NEW split seeds, to test whether the negative result
(no configuration beats the weighted training mean) is a property of the data or
an artifact of the single seed-460 partition.

CPU only. No GPU. Reuses:
  - the joint publication+Murcko-scaffold `component` column already in
    outputs/sensitivity_splits.csv (component membership is seed-independent:
    it is a union-find over scaffold and document_id, see sensitivity.py:13-21)
  - the greedy label-blind allocation from benchmark.py:scaffold_split, with the
    seed parameterized
  - the feature builders and model hyperparameter grids copied verbatim from
    sweep_mlsweep_2026-12-03.py

Nothing in this script edits or rewrites any existing result file.
"""
import collections, json, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from rdkit import Chem, RDLogger
from rdkit.Chem import MACCSkeys, Descriptors, rdFingerprintGenerator
from rdkit.Chem import rdMolDescriptors
from rdkit.Avalon import pyAvalonTools
from rdkit.ML.Descriptors import MoleculeDescriptors
from sklearn.linear_model import Ridge, Lasso
from sklearn.svm import SVR
from sklearn.ensemble import RandomForestRegressor, ExtraTreesRegressor, HistGradientBoostingRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score

RDLogger.DisableLog('rdApp.*')

HERE = Path(__file__).resolve().parent
SPLITS = HERE / 'sensitivity_splits.csv'
OUTDIR = HERE / 'out'
OUTDIR.mkdir(exist_ok=True)

PRIMARY_SEED = 460                                   # existing partition, control
NEW_SEEDS = [1061, 2729, 3539, 4517, 5231]           # the repeat
FORBIDDEN = {20000, 70000, 75000, 80000, 85000}
assert not (set(NEW_SEEDS) & FORBIDDEN), 'forbidden seed requested'
assert PRIMARY_SEED not in NEW_SEEDS

# ---------------- split (benchmark.py:scaffold_split, seed parameterized) -------------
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

# ---------------- features (verbatim from sweep_mlsweep_2026-12-03.py) ----------------
_desc_names = [d[0] for d in Descriptors._descList]
_desc_calc = MoleculeDescriptors.MolecularDescriptorCalculator(_desc_names)
_cache = {}

def rep_for_smiles(smiles):
    if smiles in _cache:
        return _cache[smiles]
    m = Chem.MolFromSmiles(smiles)
    out = {}
    g = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    out['morgan_r2_2048'] = np.frombuffer(g.GetFingerprint(m).ToBitString().encode(), 'u1') - ord('0')
    out['maccs'] = np.frombuffer(MACCSkeys.GenMACCSKeys(m).ToBitString().encode(), 'u1') - ord('0')
    out['avalon_1024'] = np.frombuffer(pyAvalonTools.GetAvalonFP(m, nBits=1024).ToBitString().encode(), 'u1') - ord('0')
    d = np.array(_desc_calc.CalcDescriptors(m), dtype=np.float64)
    d[~np.isfinite(d)] = np.nan
    out['rdkit2d_raw'] = d
    _cache[smiles] = out
    return out

BINARY_FP = ['morgan_r2_2048', 'maccs', 'avalon_1024']
REPS = ['morgan_r2_2048', 'maccs', 'avalon_1024', 'rdkit2d_std']
SVR_REPS = ['rdkit2d_std', 'morgan_r2_2048', 'maccs']   # sweep restricts svr_rbf this way

def weighted_rmse(y, p, w):
    return float(np.sqrt(np.average((np.asarray(y) - np.asarray(p))**2, weights=w)))

def rmse(y, p):
    return float(np.sqrt(np.mean((np.asarray(y) - np.asarray(p))**2)))

def rank_scores(y, p):
    if len(set(np.round(np.asarray(p), 12))) <= 1:
        return None, None
    return float(stats.spearmanr(y, p).statistic), float(stats.kendalltau(y, p).statistic)

def scaled(Xtr, Xva, Xte, dense):
    sc = StandardScaler().fit(Xtr) if dense else StandardScaler(with_mean=False).fit(Xtr)
    return sc.transform(Xtr), sc.transform(Xva), sc.transform(Xte)

def model_grid(rep, seed_for_model):
    """Exact hyperparameter grids from the 2026-12-03 sweep, for the chosen subset."""
    dense = rep not in BINARY_FP
    g = {}
    g['ridge'] = ([(f'alpha={a}', Ridge(alpha=a, random_state=seed_for_model)) for a in [0.01, 0.1, 1, 10, 100, 1000]], dense, True)
    g['lasso'] = ([(f'alpha={a}', Lasso(alpha=a, max_iter=5000)) for a in [0.001, 0.01, 0.1, 1]], dense, True)
    g['random_forest'] = ([(f'depth={d}', RandomForestRegressor(n_estimators=300, max_depth=d, min_samples_leaf=2,
                            max_features=0.5, random_state=seed_for_model, n_jobs=-1)) for d in [8, None]], None, True)
    g['extra_trees'] = ([(f'depth={d}', ExtraTreesRegressor(n_estimators=300, max_depth=d, min_samples_leaf=2,
                          max_features=0.5, random_state=seed_for_model, n_jobs=-1)) for d in [8, None]], None, True)
    g['hist_gbr'] = ([(f'lr={lr},leaves={lv}', HistGradientBoostingRegressor(learning_rate=lr, max_leaf_nodes=lv,
                       random_state=seed_for_model)) for lr in [0.05, 0.1] for lv in [15, 31]], None, True)
    if rep in SVR_REPS:
        g['svr_rbf'] = ([(f'C={c},g={gm}', SVR(C=c, gamma=gm)) for c in [1, 10] for gm in ['scale', 0.01]], dense, False)
    return g

def run_one(sub, split, target, seed):
    tr = split == 'train'; va = split == 'validation'; te = split == 'test'
    y = sub.pIC50.to_numpy()
    w = (1 / sub.groupby('inchikey').inchikey.transform('size')).to_numpy()
    smis = sub.smiles.tolist()
    base = {}
    for n in ['morgan_r2_2048', 'maccs', 'avalon_1024', 'rdkit2d_raw']:
        base[n] = np.vstack([rep_for_smiles(s)[n] for s in smis]).astype(np.float64)
    # rdkit2d_std: impute train-median, drop zero-variance, z-score on train (sweep lines 163-176)
    raw = base['rdkit2d_raw']
    med = np.nanmedian(raw[tr], axis=0); med[~np.isfinite(med)] = 0.0
    filled = np.where(np.isfinite(raw), raw, med)
    sd0 = filled[tr].std(axis=0)
    keep = sd0 > 0
    filled = filled[:, keep]
    mu = filled[tr].mean(axis=0); sd = filled[tr].std(axis=0); sd[sd == 0] = 1.0
    base['rdkit2d_std'] = (filled - mu) / sd

    recs = []
    mean_pred = np.average(y[tr], weights=w[tr])
    base_wr = weighted_rmse(y[te], np.full(te.sum(), mean_pred), w[te])
    recs.append({'target': target, 'seed': seed, 'representation': 'none', 'model': 'weighted_mean_baseline',
                 'is_baseline': True, 'weighted_val_rmse': weighted_rmse(y[va], np.full(va.sum(), mean_pred), w[va]),
                 'weighted_test_rmse': base_wr, 'test_r2': float(r2_score(y[te], np.full(te.sum(), mean_pred))),
                 'n_train': int(tr.sum()), 'n_val': int(va.sum()), 'n_test': int(te.sum()),
                 'n_train_cmpd': int(sub[tr].inchikey.nunique()), 'n_test_cmpd': int(sub[te].inchikey.nunique())})
    med_pred = float(np.median(y[tr]))
    recs.append({'target': target, 'seed': seed, 'representation': 'none', 'model': 'median_baseline',
                 'is_baseline': True, 'weighted_val_rmse': weighted_rmse(y[va], np.full(va.sum(), med_pred), w[va]),
                 'weighted_test_rmse': weighted_rmse(y[te], np.full(te.sum(), med_pred), w[te]),
                 'test_r2': float(r2_score(y[te], np.full(te.sum(), med_pred))),
                 'n_train': int(tr.sum()), 'n_val': int(va.sum()), 'n_test': int(te.sum())})

    for rep in REPS:
        X = base[rep]
        for mname, (cands, dense_scale, use_weight) in model_grid(rep, seed).items():
            Xtr, Xva, Xte = X[tr], X[va], X[te]
            if dense_scale is not None:
                Xtr, Xva, Xte = scaled(Xtr, Xva, Xte, dense=dense_scale)
            best = None
            for label, mdl in cands:
                try:
                    if use_weight:
                        try:
                            mdl.fit(Xtr, y[tr], sample_weight=w[tr])
                        except TypeError:
                            mdl.fit(Xtr, y[tr])
                    else:
                        mdl.fit(Xtr, y[tr])
                    vr = weighted_rmse(y[va], mdl.predict(Xva), w[va])
                    if best is None or vr < best[0]:
                        best = (vr, label, mdl)
                except Exception:
                    continue
            if best is None:
                continue
            vr, label, mdl = best
            p = mdl.predict(Xte)
            sp, kt = rank_scores(y[te], p)
            wr = weighted_rmse(y[te], p, w[te])
            recs.append({'target': target, 'seed': seed, 'representation': rep, 'model': mname,
                         'is_baseline': False, 'chosen_hyperparam': label,
                         'weighted_val_rmse': float(vr), 'weighted_test_rmse': wr,
                         'test_rmse': rmse(y[te], p), 'test_r2': float(r2_score(y[te], p)),
                         'test_spearman': sp, 'test_kendall': kt,
                         'beat_weighted_mean_baseline': bool(wr < base_wr),
                         'n_train': int(tr.sum()), 'n_val': int(va.sum()), 'n_test': int(te.sum())})
    return recs

def main():
    frame = pd.read_csv(SPLITS)
    all_recs = []
    t0 = time.time()
    for seed in [PRIMARY_SEED] + NEW_SEEDS:
        for target, g in frame.groupby('target'):
            sub = g.sort_values(['inchikey', 'assay_id']).reset_index(drop=True)
            if seed == PRIMARY_SEED:
                split = sub['split'].to_numpy()          # the committed partition, verbatim
                note = 'committed partition read from sensitivity_splits.csv'
            else:
                tr, va, te = scaffold_split(sub.component.to_numpy(), seed)
                split = np.empty(len(sub), dtype=object)
                split[tr] = 'train'; split[va] = 'validation'; split[te] = 'test'
                note = 'regenerated by scaffold_split on the same component column'
            recs = run_one(sub, split, target, seed)
            for r in recs:
                r['split_note'] = note
            all_recs.extend(recs)
            print(f'[{time.time()-t0:7.1f}s] seed={seed} {target}: {len(recs)} records', flush=True)
    pd.DataFrame(all_recs).to_csv(OUTDIR / 'seed_repeat_results.csv', index=False)
    json.dump({'generated': time.strftime('%Y-%m-%d %H:%M:%S %Z'),
               'primary_seed': PRIMARY_SEED, 'new_seeds': NEW_SEEDS,
               'forbidden_seeds_avoided': sorted(FORBIDDEN),
               'representations': REPS, 'svr_restricted_to': SVR_REPS,
               'split_source': 'outputs/sensitivity_splits.csv (component column reused; allocation reseeded)',
               'device': 'CPU only, Linux box, no GPU',
               'records': all_recs}, open(OUTDIR / 'seed_repeat_results.json', 'w'), indent=2)
    print('WROTE', OUTDIR / 'seed_repeat_results.json', flush=True)

if __name__ == '__main__':
    main()
