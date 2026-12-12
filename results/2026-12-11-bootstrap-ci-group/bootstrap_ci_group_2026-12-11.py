"""Group-level (connected-component) paired bootstrap CIs on weighted test-RMSE gaps.
Writes ONLY to outputs/2026-12-11-bootstrap-ci-group/. Resamples connected components
(publication/scaffold groups, the 'component' column) with replacement instead of rows.
CPU only. Does not modify any historical output.
"""
from __future__ import annotations
import json, csv
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
from rdkit import Chem
from rdkit.Avalon import pyAvalonTools
from rdkit.Chem import MACCSkeys
from sklearn.ensemble import ExtraTreesRegressor

ROOT = Path(r"C:\Users\kli03\Downloads\workshop\qbio460_project")
OUT = ROOT / "outputs" / "2026-12-11-bootstrap-ci-group"
OUT.mkdir(parents=True, exist_ok=True)

SEED = 460
RNG = np.random.default_rng(20261211)
N_BOOT = 5000

splits = list(csv.DictReader((ROOT/"outputs/sensitivity_splits.csv").open(encoding="utf-8")))
preds = list(csv.DictReader((ROOT/"outputs/sensitivity_held_out_predictions.csv").open(encoding="utf-8")))
feat = np.load(ROOT/"outputs/features.npz", allow_pickle=True)
inchikeys = list(feat["inchikeys"]); smiles_all = list(feat["smiles"])
ikey_to_idx = {k: i for i, k in enumerate(inchikeys)}
noise = json.loads((ROOT/"outputs/2026-12-06-label-noise-floor/label_noise_floor.json").read_text(encoding="utf-8"))
NOISE_SD = noise["targets"]["COX-2"]["pooled_within_compound_sd"]

def rows_for(target, split):
    return [r for r in splits if r["target"]==target and r["split"]==split]

def compound_weights(rows):
    all_t = [r for r in splits if r["target"]==rows[0]["target"]]
    cnt = Counter(r["inchikey"] for r in all_t)
    return np.array([1.0/cnt[r["inchikey"]] for r in rows], dtype=float)

def weighted_rmse(y, yhat, w):
    return float(np.sqrt(np.sum(w*(y-yhat)**2)/np.sum(w)))

def training_mean(train_rows):
    y = np.array([float(r["pIC50"]) for r in train_rows], dtype=float)
    w = compound_weights(train_rows)
    return float(np.sum(w*y)/np.sum(w))

def group_bootstrap_gap(y, yhat_model, yhat_base, w, comps, n=N_BOOT):
    comp_to_rows = defaultdict(list)
    for i,c in enumerate(comps):
        comp_to_rows[c].append(i)
    comp_keys = list(comp_to_rows.keys())
    comp_idx_arrays = [np.array(comp_to_rows[c], dtype=int) for c in comp_keys]
    n_comp = len(comp_keys)
    gaps = np.empty(n, dtype=float)
    for b in range(n):
        pick = RNG.integers(0, n_comp, size=n_comp)
        idx = np.concatenate([comp_idx_arrays[p] for p in pick])
        gaps[b] = weighted_rmse(y[idx], yhat_model[idx], w[idx]) - weighted_rmse(y[idx], yhat_base[idx], w[idx])
    lo, hi = np.quantile(gaps, [0.025, 0.975])
    point = weighted_rmse(y, yhat_model, w) - weighted_rmse(y, yhat_base, w)
    return {"point_gap": float(point), "ci95": [float(lo), float(hi)],
            "mean_boot_gap": float(np.mean(gaps)), "frac_gap_lt_0": float(np.mean(gaps<0)),
            "model_wrmse": float(weighted_rmse(y,yhat_model,w)), "baseline_wrmse": float(weighted_rmse(y,yhat_base,w)),
            "n_test_rows": int(len(y)), "n_components": int(n_comp), "n_bootstrap": int(n)}

def fp_avalon(smi):
    m=Chem.MolFromSmiles(str(smi))
    if m is None: return np.zeros(1024, dtype=np.float32)
    return (np.frombuffer(pyAvalonTools.GetAvalonFP(m,nBits=1024).ToBitString().encode(),"u1")-ord("0")).astype(np.float32)

def fp_maccs(smi):
    m=Chem.MolFromSmiles(str(smi))
    if m is None: return np.zeros(167, dtype=np.float32)
    return (np.frombuffer(MACCSkeys.GenMACCSKeys(m).ToBitString().encode(),"u1")-ord("0")).astype(np.float32)

avalon = np.vstack([fp_avalon(s) for s in smiles_all])
maccs = np.vstack([fp_maccs(s) for s in smiles_all])

def matrix_for(rows, X_all):
    idx=[ikey_to_idx[r["inchikey"]] for r in rows]
    y=np.array([float(r["pIC50"]) for r in rows], dtype=float)
    w=compound_weights(rows)
    return X_all[idx], y, w

results = {}
comp_counts = {}
for target in ("COX-2","COX-1"):
    train=rows_for(target,"train"); test=rows_for(target,"test")
    comps=[r["component"] for r in test]
    comp_counts[target]={"n_test_rows":len(test),"n_components":len(set(comps))}
    mu=training_mean(train)
    y=np.array([float(r["pIC50"]) for r in test], dtype=float)
    w=compound_weights(test); yhat_base=np.full_like(y,mu)
    for model_name,pred_key in [("morgan_random_forest","morgan"),("molformer_random_forest","molformer")]:
        pmap={(r["inchikey"],r["assay_id"]):r for r in preds if r["target"]==target and r["model"]==pred_key}
        yhat=np.array([float(pmap[(r["inchikey"],r["assay_id"])]["predicted_pIC50"]) for r in test], dtype=float)
        g=group_bootstrap_gap(y,yhat,yhat_base,w,comps)
        results[target+":"+model_name]={**g,"source":"sensitivity_held_out_predictions.csv"}

# COX-2 avalon ET val-selected
tr=rows_for("COX-2","train"); te=rows_for("COX-2","test")
Xtr,ytr,wtr=matrix_for(tr,avalon); Xte,yte,wte=matrix_for(te,avalon); mu=training_mean(tr)
et=ExtraTreesRegressor(n_estimators=300,max_depth=8,min_samples_leaf=2,max_features=0.5,random_state=SEED,n_jobs=1)
et.fit(Xtr,ytr,sample_weight=wtr); yhat=et.predict(Xte)
g=group_bootstrap_gap(yte,yhat,np.full_like(yte,mu),wte,[r["component"] for r in te])
results["COX-2:avalon_extra_trees_val_selected"]={**g,"source":"retrained sweep hyperparameters","expected_paper_wrmse":1.0229}

# COX-1 maccs ET test-selected ceiling
tr1=rows_for("COX-1","train"); te1=rows_for("COX-1","test")
Xtr1,ytr1,wtr1=matrix_for(tr1,maccs); Xte1,yte1,wte1=matrix_for(te1,maccs); mu1=training_mean(tr1)
et1=ExtraTreesRegressor(n_estimators=300,max_depth=8,min_samples_leaf=2,max_features=0.5,random_state=SEED,n_jobs=1)
et1.fit(Xtr1,ytr1,sample_weight=wtr1); yhat1=et1.predict(Xte1)
g1=group_bootstrap_gap(yte1,yhat1,np.full_like(yte1,mu1),wte1,[r["component"] for r in te1])
results["COX-1:maccs_extra_trees_test_selected_ceiling"]={**g1,"source":"retrained sweep hyperparameters","expected_paper_wrmse":1.1629}

out={"manifest":{"n_bootstrap":N_BOOT,"bootstrap_seed":20261211,"model_seed":SEED,
     "resampling_unit":"connected component (joint publication/scaffold group; 'component' column)",
     "method":"paired cluster bootstrap of weighted RMSE gap (model - baseline); resample components with replacement; 95% percentile interval",
     "note":"Matches the group-based split design. Negative gap favors the model."},
     "component_counts":comp_counts,
     "label_noise_floor_cox2_pooled_within_compound_sd":NOISE_SD,
     "baseline_cox2":results["COX-2:morgan_random_forest"]["baseline_wrmse"],
     "baseline_cox1":results["COX-1:morgan_random_forest"]["baseline_wrmse"],
     "results":results}
(OUT/"bootstrap_group_results.json").write_text(json.dumps(out,indent=2),encoding="utf-8")
print("COMPONENT_COUNTS", json.dumps(comp_counts))
for k,v in results.items():
    print(k, "wrmse=%.4f"%v["model_wrmse"], "gap=%+.4f"%v["point_gap"], "CI=[%+.4f, %+.4f]"%(v["ci95"][0],v["ci95"][1]), "P(<0)=%.3f"%v["frac_gap_lt_0"], "ncomp=%d"%v["n_components"])
print("WROTE", OUT)
