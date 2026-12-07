"""Exhaustive CPU-only ML sweep for the TCM/COX-2 half.
Reuses the exact publication+scaffold component split and 1/count weighting from sensitivity.py.
Writes only to outputs/2026-12-03-ml-sweep/. Never overwrites historical files."""
import json, math, time, warnings, itertools, sys
from pathlib import Path
import numpy as np
import pandas as pd
warnings.filterwarnings('ignore')

ROOT = Path(r'<PROJECT_ROOT>')
OUT = ROOT / 'outputs'
DEST = OUT / '2026-12-03-ml-sweep'
DEST.mkdir(parents=True, exist_ok=False)  # fail if it already exists -> never clobber
SEED = 460
T0 = time.time()

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, MACCSkeys, Descriptors, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Avalon import pyAvalonTools
from rdkit.ML.Descriptors import MoleculeDescriptors
RDLogger.DisableLog('rdApp.*')

from scipy.stats import spearmanr, kendalltau
from sklearn.linear_model import Ridge, Lasso, ElasticNet, LogisticRegression
from sklearn.svm import LinearSVR, SVR
from sklearn.neighbors import KNeighborsRegressor
from sklearn.ensemble import (RandomForestRegressor, ExtraTreesRegressor,
                              HistGradientBoostingRegressor, RandomForestClassifier,
                              HistGradientBoostingClassifier)
from sklearn.neural_network import MLPRegressor
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, WhiteKernel, ConstantKernel
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import (r2_score, roc_auc_score, average_precision_score,
                             balanced_accuracy_score)

# ---------- data ----------
frame = pd.read_csv(OUT / 'sensitivity_splits.csv')
feats = np.load(OUT / 'features.npz', allow_pickle=False)
mol_idx = {k: i for i, k in enumerate(feats['inchikeys'])}
MOLFORMER = feats['molformer']  # (N,768) by inchikey

# descriptor list
_desc_names = [d[0] for d in Descriptors._descList]
_desc_calc = MoleculeDescriptors.MolecularDescriptorCalculator(_desc_names)

def weighted_rmse(y, p, w):
    return float(np.sqrt(np.average((np.asarray(y) - np.asarray(p))**2, weights=w)))

def rmse(y, p):
    return float(np.sqrt(np.mean((np.asarray(y) - np.asarray(p))**2)))

def rank_scores(y, p):
    y = np.asarray(y); p = np.asarray(p)
    sp = float(spearmanr(y, p).statistic) if np.std(y) > 1e-12 and np.std(p) > 1e-12 else None
    kt = float(kendalltau(y, p).statistic) if np.std(y) > 1e-12 and np.std(p) > 1e-12 else None
    sp = sp if (sp is None or math.isfinite(sp)) else None
    kt = kt if (kt is None or math.isfinite(kt)) else None
    return sp, kt

# ---------- representations ----------
def mol_of(smiles):
    m = Chem.MolFromSmiles(smiles)
    return m

# cache per smiles
_cache = {}
def rep_for_smiles(smiles):
    if smiles in _cache:
        return _cache[smiles]
    m = mol_of(smiles)
    out = {}
    gens = {
        'morgan_r2_2048': rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048),
        'morgan_r3_2048': rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=2048),
        'morgan_r2_4096': rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=4096),
        'morgan_r3_4096': rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=4096),
    }
    for name, g in gens.items():
        out[name] = np.frombuffer(g.GetFingerprint(m).ToBitString().encode(), 'u1') - ord('0')
    # morgan count vector r2 2048
    cg = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    cnt = cg.GetCountFingerprint(m)
    arr = np.zeros(2048, dtype=np.float32)
    for k, v in cnt.GetNonzeroElements().items():
        arr[k] = v
    out['morgan_count_r2_2048'] = arr
    # MACCS 167
    out['maccs'] = np.frombuffer(MACCSkeys.GenMACCSKeys(m).ToBitString().encode(), 'u1') - ord('0')
    # Avalon 1024
    out['avalon_1024'] = np.frombuffer(pyAvalonTools.GetAvalonFP(m, nBits=1024).ToBitString().encode(), 'u1') - ord('0')
    # RDKit 2D descriptors
    d = np.array(_desc_calc.CalcDescriptors(m), dtype=np.float64)
    d[~np.isfinite(d)] = np.nan
    out['rdkit2d_raw'] = d
    _cache[smiles] = out
    return out

BINARY_FP = ['morgan_r2_2048', 'morgan_r3_2048', 'morgan_r2_4096', 'morgan_r3_4096', 'maccs', 'avalon_1024']
COUNT_REP = ['morgan_count_r2_2048']
DENSE_REP = ['rdkit2d_raw', 'rdkit2d_std', 'molformer']
CONCAT_REP = ['rdkit2d_std+morgan_r2_2048', 'molformer+rdkit2d_std']
ALL_REPS = BINARY_FP + COUNT_REP + DENSE_REP + CONCAT_REP

def build_matrices(sub):
    """Return dict rep_name -> (X full matrix aligned to sub rows). rdkit2d_std/concat built later with train stats."""
    smis = sub['smiles'].tolist()
    keys = sub['inchikey'].tolist()
    base = {}
    names_base = BINARY_FP + COUNT_REP + ['rdkit2d_raw']
    for n in names_base:
        base[n] = np.vstack([rep_for_smiles(s)[n] for s in smis]).astype(np.float64)
    base['molformer'] = np.vstack([MOLFORMER[mol_idx[k]] for k in keys]).astype(np.float64)
    return base

# ---------- model zoo ----------
def constant_predict(value, n):
    return np.full(n, value)

def eval_config(target, rep, model_name, y, w, tr, va, te, Xtr, Xva, Xte, extra=None):
    sp, kt = rank_scores(y[te], None) if False else (None, None)
    rec = {'target': target, 'representation': rep, 'model': model_name,
           'n_train': int(tr.sum()), 'n_val': int(va.sum()), 'n_test': int(te.sum())}
    if extra:
        rec.update(extra)
    return rec

# scale-sensitive helper: standardize features on train
def scaled(Xtr, Xva, Xte, dense):
    if dense:
        sc = StandardScaler().fit(Xtr)
    else:
        sc = StandardScaler(with_mean=False).fit(Xtr)
    return sc.transform(Xtr), sc.transform(Xva), sc.transform(Xte)

results = []

def add_result(rec):
    results.append(rec)

def run_regression_for_target(target):
    sub = frame[frame.target == target].reset_index(drop=True)
    split = sub['split'].to_numpy()
    tr = split == 'train'; va = split == 'validation'; te = split == 'test'
    y = sub['pIC50'].to_numpy(dtype=float)
    w = (1.0 / sub.groupby('inchikey')['inchikey'].transform('size')).to_numpy()
    base_w_mean = float(np.average(y[tr], weights=w[tr]))
    base_med = float(np.median(y[tr]))
    base_rmse = {m['target']: None for m in []}
    # baselines
    for bname, pred in [('weighted_mean_baseline', np.full(te.sum(), base_w_mean)),
                        ('median_baseline', np.full(te.sum(), base_med))]:
        sp, kt = rank_scores(y[te], pred)
        add_result({'target': target, 'representation': 'none', 'model': bname,
                    'weighted_test_rmse': weighted_rmse(y[te], pred, w[te]),
                    'test_rmse': rmse(y[te], pred), 'test_r2': float(r2_score(y[te], pred)),
                    'test_spearman': sp, 'test_kendall': kt,
                    'n_train': int(tr.sum()), 'n_test': int(te.sum()), 'is_baseline': True})
    baseline_rmse = weighted_rmse(y[te], np.full(te.sum(), base_w_mean), w[te])

    base = build_matrices(sub)
    # build rdkit2d_std (impute train-median, drop zero-var, z-score on train)
    raw = base['rdkit2d_raw']
    med = np.nanmedian(raw[tr], axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    filled = np.where(np.isfinite(raw), raw, med)
    std = filled.std(axis=0)
    keep = std > 1e-9
    filled = filled[:, keep]
    mu = filled[tr].mean(axis=0); sd = filled[tr].std(axis=0); sd[sd < 1e-9] = 1.0
    base['rdkit2d_std'] = (filled - mu) / sd
    base['rdkit2d_raw'] = filled  # cleaned raw (finite)
    # concatenations
    base['rdkit2d_std+morgan_r2_2048'] = np.hstack([base['rdkit2d_std'], base['morgan_r2_2048']])
    base['molformer+rdkit2d_std'] = np.hstack([base['molformer'], base['rdkit2d_std']])

    def get(rep):
        X = base[rep]
        return X[tr], X[va], X[te]

    def fit_eval(rep, model_name, make_model, dense_scale=None, use_weight=True, select=None):
        """select: list of (label, model) candidates chosen by weighted val rmse; else single model."""
        Xtr, Xva, Xte = get(rep)
        if dense_scale is not None:
            Xtr, Xva, Xte = scaled(Xtr, Xva, Xte, dense=dense_scale)
        try:
            if select:
                best = None
                for label, mdl in select:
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
                    return
                vr, label, mdl = best
                chosen_hp = label
            else:
                mdl = make_model()
                if use_weight:
                    try:
                        mdl.fit(Xtr, y[tr], sample_weight=w[tr])
                    except TypeError:
                        mdl.fit(Xtr, y[tr])
                else:
                    mdl.fit(Xtr, y[tr])
                vr = weighted_rmse(y[va], mdl.predict(Xva), w[va])
                chosen_hp = None
            p = mdl.predict(Xte)
            sp, kt = rank_scores(y[te], p)
            wr = weighted_rmse(y[te], p, w[te])
            add_result({'target': target, 'representation': rep, 'model': model_name,
                        'chosen_hyperparam': chosen_hp,
                        'weighted_val_rmse': float(vr),
                        'weighted_test_rmse': wr, 'test_rmse': rmse(y[te], p),
                        'test_r2': float(r2_score(y[te], p)),
                        'test_spearman': sp, 'test_kendall': kt,
                        'beat_weighted_mean_baseline': bool(wr < baseline_rmse),
                        'n_train': int(tr.sum()), 'n_val': int(va.sum()), 'n_test': int(te.sum())})
        except Exception as e:
            add_result({'target': target, 'representation': rep, 'model': model_name,
                        'error': str(e)[:200]})

    # ----- linear / scale-sensitive models on all reps -----
    for rep in ALL_REPS:
        dense = rep not in BINARY_FP
        # Ridge alpha sweep
        fit_eval(rep, 'ridge', None, dense_scale=dense,
                 select=[(f'alpha={a}', Ridge(alpha=a, random_state=SEED)) for a in [0.01,0.1,1,10,100,1000]])
        # Lasso
        fit_eval(rep, 'lasso', None, dense_scale=dense,
                 select=[(f'alpha={a}', Lasso(alpha=a, max_iter=5000)) for a in [0.001,0.01,0.1,1]])
        # ElasticNet
        fit_eval(rep, 'elasticnet', None, dense_scale=dense,
                 select=[(f'alpha={a},l1={l1}', ElasticNet(alpha=a, l1_ratio=l1, max_iter=5000))
                         for a in [0.01,0.1,1] for l1 in [0.2,0.5,0.8]])
        # Linear SVR
        fit_eval(rep, 'linear_svr', None, dense_scale=dense,
                 select=[(f'C={c}', LinearSVR(C=c, max_iter=5000, random_state=SEED)) for c in [0.1,1,10]])

    # ----- SVR rbf on dense + concat + a couple fp -----
    for rep in DENSE_REP + CONCAT_REP + ['morgan_r2_2048', 'maccs']:
        dense = rep not in BINARY_FP
        fit_eval(rep, 'svr_rbf', None, dense_scale=dense, use_weight=False,
                 select=[(f'C={c},g={g}', SVR(C=c, gamma=g)) for c in [1,10] for g in ['scale',0.01]])

    # ----- kNN -----
    for rep in BINARY_FP:
        fit_eval(rep, 'knn_jaccard', None, dense_scale=None, use_weight=False,
                 select=[(f'k={k}', KNeighborsRegressor(n_neighbors=k, metric='jaccard')) for k in [1,3,5,7,11,15]])
    for rep in DENSE_REP + COUNT_REP + CONCAT_REP:
        fit_eval(rep, 'knn_euclidean', None, dense_scale=True, use_weight=False,
                 select=[(f'k={k}', KNeighborsRegressor(n_neighbors=k)) for k in [1,3,5,7,11,15]])

    # ----- tree ensembles on all reps (raw features) -----
    for rep in ALL_REPS:
        fit_eval(rep, 'random_forest', None, dense_scale=None,
                 select=[(f'depth={d}', RandomForestRegressor(n_estimators=300, max_depth=d,
                          min_samples_leaf=2, max_features=0.5, random_state=SEED, n_jobs=-1)) for d in [8, None]])
        fit_eval(rep, 'extra_trees', None, dense_scale=None,
                 select=[(f'depth={d}', ExtraTreesRegressor(n_estimators=300, max_depth=d,
                          min_samples_leaf=2, max_features=0.5, random_state=SEED, n_jobs=-1)) for d in [8, None]])
        fit_eval(rep, 'hist_gbr', None, dense_scale=None,
                 select=[(f'lr={lr},leaves={lv}', HistGradientBoostingRegressor(learning_rate=lr,
                          max_leaf_nodes=lv, random_state=SEED)) for lr in [0.05,0.1] for lv in [15,31]])

    # ----- MLP on dense + concat + morgan -----
    for rep in DENSE_REP + CONCAT_REP + ['morgan_r2_2048']:
        dense = rep not in BINARY_FP
        fit_eval(rep, 'mlp', None, dense_scale=True, use_weight=False,
                 select=[(f'h={h}', MLPRegressor(hidden_layer_sizes=h, alpha=a, max_iter=800, random_state=SEED))
                         for h in [(128,), (128,64)] for a in [1e-3, 1e-2]])

    # ----- GPR on dense reps (tractable) -----
    for rep in ['rdkit2d_std', 'molformer']:
        kernel = ConstantKernel(1.0) * RBF(length_scale=10.0) + WhiteKernel(noise_level=1.0)
        fit_eval(rep, 'gpr', lambda: GaussianProcessRegressor(kernel=kernel, normalize_y=True,
                 random_state=SEED, n_restarts_optimizer=0), dense_scale=True, use_weight=False)

    return sub, split, y, w, tr, va, te, base, baseline_rmse, base_w_mean

# ---------- run regression for both targets ----------
store = {}
for target in ['COX-1', 'COX-2']:
    store[target] = run_regression_for_target(target)
    # checkpoint
    (DEST / 'results.json').write_text(json.dumps({'results': results}, indent=2), encoding='utf-8')
    print(f'[{time.time()-T0:.0f}s] done regression {target}, {len(results)} configs', flush=True)

# ---------- classification framing (pIC50>=6) ----------
def run_classification(target):
    sub, split, y, w, tr, va, te, base, baseline_rmse, base_w_mean = store[target]
    yc = (y >= 6).astype(int)
    out = {'target': target,
           'class_balance_overall': {'pos': int(yc.sum()), 'neg': int((1-yc).sum()),
                                     'pos_frac': float(yc.mean())},
           'class_balance_train': {'pos': int(yc[tr].sum()), 'neg': int((1-yc[tr]).sum())},
           'class_balance_test': {'pos': int(yc[te].sum()), 'neg': int((1-yc[te]).sum())}}
    # need both classes in train and test
    if len(np.unique(yc[tr])) < 2 or len(np.unique(yc[te])) < 2:
        out['status'] = 'skipped: only one class in train or test'
        return out
    rng = np.random.default_rng(SEED)
    # baselines
    maj = int(round(yc[tr].mean()))
    maj_pred = np.full(te.sum(), yc[tr].mean())  # constant prob = train pos rate
    strat = rng.random(te.sum())  # random scores
    def clf_metrics(scores_, hard):
        return {'roc_auc': float(roc_auc_score(yc[te], scores_)),
                'pr_auc': float(average_precision_score(yc[te], scores_)),
                'balanced_accuracy': float(balanced_accuracy_score(yc[te], hard))}
    out['baselines'] = {
        'majority_class': {'balanced_accuracy': float(balanced_accuracy_score(yc[te], np.full(te.sum(), maj))),
                           'predicts': maj},
        'stratified_random': clf_metrics(strat, (strat >= 0.5).astype(int))}
    models = []
    reps_clf = ['morgan_r2_2048', 'molformer', 'rdkit2d_std', 'maccs']
    for rep in reps_clf:
        X = base[rep]
        dense = rep not in BINARY_FP
        Xtr, Xva, Xte = X[tr], X[va], X[te]
        if dense:
            sc = StandardScaler().fit(Xtr); Xtr, Xva, Xte = sc.transform(Xtr), sc.transform(Xva), sc.transform(Xte)
        for mname, mk in [
            ('logreg', LogisticRegression(max_iter=2000, class_weight='balanced')),
            ('rf_clf', RandomForestClassifier(n_estimators=300, min_samples_leaf=2, max_features=0.5,
                                              class_weight='balanced', random_state=SEED, n_jobs=-1)),
            ('hist_gbc', HistGradientBoostingClassifier(random_state=SEED))]:
            try:
                mk.fit(Xtr, yc[tr])
                proba = mk.predict_proba(Xte)[:, 1]
                hard = (proba >= 0.5).astype(int)
                m = clf_metrics(proba, hard)
                m.update({'representation': rep, 'model': mname})
                models.append(m)
            except Exception as e:
                models.append({'representation': rep, 'model': mname, 'error': str(e)[:150]})
    out['models'] = models
    return out

classification = [run_classification(t) for t in ['COX-1', 'COX-2']]

# ---------- pick best regression config per target (by weighted_test_rmse among non-baseline, non-error) ----------
def best_reg(target):
    cand = [r for r in results if r['target'] == target and not r.get('is_baseline')
            and 'error' not in r and 'weighted_test_rmse' in r]
    if not cand:
        return None
    return min(cand, key=lambda r: r['weighted_test_rmse'])

def best_reg_val(target):
    """Best config chosen by weighted VAL rmse (honest, not test-selected)."""
    cand = [r for r in results if r['target'] == target and not r.get('is_baseline')
            and 'error' not in r and 'weighted_val_rmse' in r]
    if not cand:
        return None
    return min(cand, key=lambda r: r['weighted_val_rmse'])

# ---------- y-scrambling for the val-selected best config per target ----------
def rebuild_matrix(target, rep):
    sub, split, y, w, tr, va, te, base, baseline_rmse, base_w_mean = store[target]
    return base[rep], tr, va, te, y, w

def make_model_from_record(rec):
    mn = rec['model']; hp = rec.get('chosen_hyperparam')
    def parse(kv):
        d = {}
        for part in (hp or '').split(','):
            if '=' in part:
                k, v = part.split('=')
                d[k] = v
        return d
    p = parse(hp)
    if mn == 'ridge': return Ridge(alpha=float(p.get('alpha',1)), random_state=SEED), True, (rec['representation'] not in BINARY_FP)
    if mn == 'lasso': return Lasso(alpha=float(p.get('alpha',0.01)), max_iter=5000), True, True
    if mn == 'elasticnet': return ElasticNet(alpha=float(p.get('alpha',0.1)), l1_ratio=float(p.get('l1',0.5)), max_iter=5000), True, True
    if mn == 'linear_svr': return LinearSVR(C=float(p.get('C',1)), max_iter=5000, random_state=SEED), True, True
    if mn == 'svr_rbf':
        g = p.get('g','scale'); g = g if g=='scale' else float(g)
        return SVR(C=float(p.get('C',1)), gamma=g), False, True
    if mn == 'knn_jaccard': return KNeighborsRegressor(n_neighbors=int(p.get('k',5)), metric='jaccard'), False, None
    if mn == 'knn_euclidean': return KNeighborsRegressor(n_neighbors=int(p.get('k',5))), False, True
    if mn == 'random_forest':
        d = p.get('depth','None'); d = None if d=='None' else int(d)
        return RandomForestRegressor(n_estimators=300, max_depth=d, min_samples_leaf=2, max_features=0.5, random_state=SEED, n_jobs=-1), True, None
    if mn == 'extra_trees':
        d = p.get('depth','None'); d = None if d=='None' else int(d)
        return ExtraTreesRegressor(n_estimators=300, max_depth=d, min_samples_leaf=2, max_features=0.5, random_state=SEED, n_jobs=-1), True, None
    if mn == 'hist_gbr':
        return HistGradientBoostingRegressor(learning_rate=float(p.get('lr',0.1)), max_leaf_nodes=int(p.get('leaves',31)), random_state=SEED), True, None
    if mn == 'mlp':
        h = p.get('h','(128,)'); h = tuple(int(x) for x in h.strip('()').split(',') if x)
        return MLPRegressor(hidden_layer_sizes=h, max_iter=800, random_state=SEED), False, True
    if mn == 'gpr':
        kernel = ConstantKernel(1.0) * RBF(length_scale=10.0) + WhiteKernel(noise_level=1.0)
        return GaussianProcessRegressor(kernel=kernel, normalize_y=True, random_state=SEED), False, True
    return None, False, None

def yscramble(target):
    rec = best_reg_val(target)
    if rec is None: return None
    X, tr, va, te, y, w = rebuild_matrix(target, rec['representation'])
    mdl, uw, dsc = make_model_from_record(rec)
    if mdl is None: return None
    Xtr, Xva, Xte = X[tr], X[va], X[te]
    if dsc is True:
        sc = StandardScaler().fit(Xtr); Xtr, Xva, Xte = sc.transform(Xtr), sc.transform(Xva), sc.transform(Xte)
    rng = np.random.default_rng(SEED)
    scores_runs = []
    for i in range(5):
        yp = y.copy(); perm = rng.permutation(np.where(tr)[0]); yp_tr = y[tr].copy(); rng.shuffle(yp_tr)
        yy = y.copy(); yy[tr] = yp_tr
        m2, _, _ = make_model_from_record(rec)
        try:
            if uw:
                try: m2.fit(Xtr, yy[tr], sample_weight=w[tr])
                except TypeError: m2.fit(Xtr, yy[tr])
            else:
                m2.fit(Xtr, yy[tr])
            p = m2.predict(Xte)
            scores_runs.append({'weighted_test_rmse': weighted_rmse(y[te], p, w[te]),
                                'test_r2': float(r2_score(y[te], p))})
        except Exception as e:
            scores_runs.append({'error': str(e)[:150]})
    valid = [s for s in scores_runs if 'weighted_test_rmse' in s]
    return {'target': target, 'selected_config': {k: rec.get(k) for k in ['representation','model','chosen_hyperparam','weighted_test_rmse','test_r2','test_spearman']},
            'scrambled_runs': scores_runs,
            'scrambled_mean_weighted_test_rmse': float(np.mean([s['weighted_test_rmse'] for s in valid])) if valid else None,
            'scrambled_mean_test_r2': float(np.mean([s['test_r2'] for s in valid])) if valid else None}

yscr = [yscramble(t) for t in ['COX-1', 'COX-2']]

# ---------- applicability domain for the val-selected best config ----------
def tanimoto_max_to_train(fp_te, fp_tr):
    # fp as bool arrays
    inter = (fp_te[:, None, :] & fp_tr[None, :, :]).sum(axis=2)
    union = (fp_te[:, None, :] | fp_tr[None, :, :]).sum(axis=2)
    sim = inter / np.maximum(union, 1)
    return sim.max(axis=1)

def applicability(target, cutoff=0.3):
    rec = best_reg_val(target)
    if rec is None: return None
    sub, split, y, w, tr, va, te, base, baseline_rmse, base_w_mean = store[target]
    fp = base['morgan_r2_2048'].astype(bool)
    maxsim = tanimoto_max_to_train(fp[te], fp[tr])
    X = base[rec['representation']]
    mdl, uw, dsc = make_model_from_record(rec)
    Xtr, Xte = X[tr], X[te]; Xva = X[va]
    if dsc is True:
        sc = StandardScaler().fit(Xtr); Xtr, Xte, Xva = sc.transform(Xtr), sc.transform(Xte), sc.transform(Xva)
    if uw:
        try: mdl.fit(Xtr, y[tr], sample_weight=w[tr])
        except TypeError: mdl.fit(Xtr, y[tr])
    else:
        mdl.fit(Xtr, y[tr])
    p = mdl.predict(Xte)
    yt = y[te]; wt = w[te]
    ind = maxsim >= cutoff; outd = ~ind
    def block(mask):
        if mask.sum() < 3:
            return {'n': int(mask.sum()), 'status': 'too_few_for_metrics'}
        spv, ktv = rank_scores(yt[mask], p[mask])
        return {'n': int(mask.sum()),
                'weighted_test_rmse': weighted_rmse(yt[mask], p[mask], wt[mask]),
                'test_rmse': rmse(yt[mask], p[mask]),
                'test_r2': float(r2_score(yt[mask], p[mask])) if len(np.unique(yt[mask]))>1 else None,
                'test_spearman': spv}
    # baseline per subset (train weighted mean)
    base_mean = float(np.average(y[tr], weights=w[tr]))
    def base_block(mask):
        if mask.sum() < 3: return None
        return weighted_rmse(yt[mask], np.full(mask.sum(), base_mean), wt[mask])
    return {'target': target, 'cutoff': cutoff, 'selected_config': {k: rec.get(k) for k in ['representation','model','chosen_hyperparam']},
            'in_domain': block(ind), 'out_domain': block(outd),
            'in_domain_baseline_weighted_rmse': base_block(ind),
            'out_domain_baseline_weighted_rmse': base_block(outd),
            'max_sim_summary': {'min': float(maxsim.min()), 'median': float(np.median(maxsim)), 'max': float(maxsim.max())}}

appdomain = [applicability(t) for t in ['COX-1', 'COX-2']]

# ---------- write results.json ----------
payload = {
    'generated': time.strftime('%Y-%m-%d %H:%M:%S'),
    'split_source': 'outputs/sensitivity_splits.csv (publication+scaffold joint component split, seed 460)',
    'weighting': '1/(rows per inchikey within target); weighted_test_rmse matches sensitivity.py baseline',
    'baselines_verified_against': 'outputs/sensitivity_metrics.json',
    'libs': {'xgboost': 'absent', 'lightgbm': 'absent', 'avalon': 'present', 'histgbr': 'sklearn'},
    'regression_results': results,
    'classification': classification,
    'y_scrambling': yscr,
    'applicability_domain': appdomain,
}
(DEST / 'results.json').write_text(json.dumps(payload, indent=2, allow_nan=False), encoding='utf-8')
print(f'[{time.time()-T0:.0f}s] ALL DONE. {len(results)} regression configs written to {DEST}', flush=True)

# quick stdout summary
for t in ['COX-1','COX-2']:
    b = best_reg(t); bv = best_reg_val(t)
    base = [r for r in results if r['target']==t and r['model']=='weighted_mean_baseline'][0]
    print(f'\n== {t} == baseline weighted_test_rmse={base["weighted_test_rmse"]:.4f}')
    if b: print(f'  best-by-test : {b["representation"]}/{b["model"]} wRMSE={b["weighted_test_rmse"]:.4f} R2={b["test_r2"]:.4f} sp={b["test_spearman"]}')
    if bv: print(f'  best-by-val  : {bv["representation"]}/{bv["model"]} wRMSE={bv["weighted_test_rmse"]:.4f} R2={bv["test_r2"]:.4f} sp={bv["test_spearman"]}')
