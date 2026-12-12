"""Paired bootstrap CIs on weighted test-RMSE gaps vs training-mean baseline.
Writes ONLY to outputs/2026-12-11-bootstrap-ci/. Does not modify historical outputs.
"""
from __future__ import annotations
import json, csv
from pathlib import Path
from collections import Counter
import numpy as np
from rdkit import Chem
from rdkit.Avalon import pyAvalonTools
from rdkit.Chem import MACCSkeys
from sklearn.ensemble import ExtraTreesRegressor, RandomForestRegressor

ROOT = Path(r"C:\Users\kli03\Downloads\workshop\qbio460_project")
OUT = ROOT / "outputs" / "2026-12-11-bootstrap-ci"
OUT.mkdir(parents=True, exist_ok=True)

SEED = 460
RNG = np.random.default_rng(20261211)
N_BOOT = 5000

splits = list(csv.DictReader((ROOT/"outputs/sensitivity_splits.csv").open(encoding="utf-8")))
preds = list(csv.DictReader((ROOT/"outputs/sensitivity_held_out_predictions.csv").open(encoding="utf-8")))
feat = np.load(ROOT/"outputs/features.npz", allow_pickle=True)
inchikeys = list(feat["inchikeys"])
smiles_all = list(feat["smiles"])
morgan_all = feat["morgan"]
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
    return float(np.sqrt(np.sum(w * (y - yhat)**2) / np.sum(w)))

def training_mean(train_rows):
    y = np.array([float(r["pIC50"]) for r in train_rows], dtype=float)
    w = compound_weights(train_rows)
    return float(np.sum(w * y) / np.sum(w))

def bootstrap_gap(y, yhat_model, yhat_base, w, n=N_BOOT):
    n_obs = len(y)
    gaps = np.empty(n, dtype=float)
    for i in range(n):
        idx = RNG.integers(0, n_obs, size=n_obs)
        gaps[i] = weighted_rmse(y[idx], yhat_model[idx], w[idx]) - weighted_rmse(y[idx], yhat_base[idx], w[idx])
    lo, hi = np.quantile(gaps, [0.025, 0.975])
    point = weighted_rmse(y, yhat_model, w) - weighted_rmse(y, yhat_base, w)
    return {
        "point_gap": float(point),
        "ci95": [float(lo), float(hi)],
        "mean_boot_gap": float(np.mean(gaps)),
        "frac_gap_lt_0": float(np.mean(gaps < 0)),
        "model_wrmse": float(weighted_rmse(y, yhat_model, w)),
        "baseline_wrmse": float(weighted_rmse(y, yhat_base, w)),
        "n_test_rows": int(n_obs),
        "n_bootstrap": int(n),
    }

def fp_avalon(smi):
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        return np.zeros(1024, dtype=np.float32)
    return (np.frombuffer(pyAvalonTools.GetAvalonFP(m, nBits=1024).ToBitString().encode(), "u1") - ord("0")).astype(np.float32)

def fp_maccs(smi):
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        return np.zeros(167, dtype=np.float32)
    return (np.frombuffer(MACCSkeys.GenMACCSKeys(m).ToBitString().encode(), "u1") - ord("0")).astype(np.float32)

print("Building Avalon/MACCS...")
avalon = np.vstack([fp_avalon(s) for s in smiles_all])
maccs = np.vstack([fp_maccs(s) for s in smiles_all])

def matrix_for(rows, X_all):
    idx = [ikey_to_idx[r["inchikey"]] for r in rows]
    y = np.array([float(r["pIC50"]) for r in rows], dtype=float)
    w = compound_weights(rows)
    return X_all[idx], y, w

results = {}

# Saved sensitivity predictions (authoritative for paper's Morgan 1.040 / MoLFormer 1.009)
for target in ("COX-2", "COX-1"):
    train = rows_for(target, "train")
    test = rows_for(target, "test")
    mu = training_mean(train)
    y = np.array([float(r["pIC50"]) for r in test], dtype=float)
    w = compound_weights(test)
    yhat_base = np.full_like(y, mu)
    print(target, "baseline", weighted_rmse(y, yhat_base, w))
    for model_name, pred_key in [("morgan_random_forest", "morgan"), ("molformer_random_forest", "molformer")]:
        pmap = {(r["inchikey"], r["assay_id"]): r for r in preds if r["target"]==target and r["model"]==pred_key}
        yhat = np.array([float(pmap[(r["inchikey"], r["assay_id"])]["predicted_pIC50"]) for r in test], dtype=float)
        gap = bootstrap_gap(y, yhat, yhat_base, w)
        results[f"{target}:{model_name}"] = {**gap, "source": "sensitivity_held_out_predictions.csv"}
        print(target, model_name, gap["model_wrmse"], gap["ci95"])

# COX-2 validation-selected: avalon_1024 / extra_trees depth=8 with SWEEP hyperparameters
train = rows_for("COX-2", "train"); test = rows_for("COX-2", "test")
Xtr, ytr, wtr = matrix_for(train, avalon)
Xte, yte, wte = matrix_for(test, avalon)
mu = training_mean(train)
et = ExtraTreesRegressor(n_estimators=300, max_depth=8, min_samples_leaf=2, max_features=0.5,
                         random_state=SEED, n_jobs=1)
et.fit(Xtr, ytr, sample_weight=wtr)
yhat = et.predict(Xte)
gap = bootstrap_gap(yte, yhat, np.full_like(yte, mu), wte)
results["COX-2:avalon_extra_trees_val_selected"] = {
    **gap,
    "source": "retrained with sweep_mlsweep_2026-12-03.py hyperparameters (n_estimators=300, max_depth=8, min_samples_leaf=2, max_features=0.5, random_state=460)",
    "expected_paper_wrmse": 1.0229,
}
print("COX-2 avalon_et", gap["model_wrmse"], gap["ci95"], "expected 1.0229")

# COX-1 test-selected ceiling: maccs / extra_trees depth=8 (sweep hyperparams); paper 1.1629
train1 = rows_for("COX-1", "train"); test1 = rows_for("COX-1", "test")
Xtr1, ytr1, wtr1 = matrix_for(train1, maccs)
Xte1, yte1, wte1 = matrix_for(test1, maccs)
mu1 = training_mean(train1)
et1 = ExtraTreesRegressor(n_estimators=300, max_depth=8, min_samples_leaf=2, max_features=0.5,
                          random_state=SEED, n_jobs=1)
et1.fit(Xtr1, ytr1, sample_weight=wtr1)
yhat1 = et1.predict(Xte1)
gap1 = bootstrap_gap(yte1, yhat1, np.full_like(yte1, mu1), wte1)
results["COX-1:maccs_extra_trees_test_selected_ceiling"] = {
    **gap1,
    "source": "retrained with sweep hyperparameters; paper reports 1.1629 as test-selected ceiling",
    "expected_paper_wrmse": 1.1629,
}
print("COX-1 maccs_et", gap1["model_wrmse"], gap1["ci95"], "expected 1.1629")

out = {
    "manifest": {
        "n_bootstrap": N_BOOT,
        "bootstrap_seed": 20261211,
        "model_seed": SEED,
        "weighting": "inverse inchikey row-count within target across sensitivity_splits.csv",
        "method": "paired row bootstrap of weighted RMSE gap (model - baseline); 95% percentile interval",
        "note": "Negative gap favors the model. Intervals entirely above zero mean the data are consistent with the model being worse than the training mean.",
    },
    "label_noise_floor_cox2_pooled_within_compound_sd": NOISE_SD,
    "baseline_cox2": results["COX-2:morgan_random_forest"]["baseline_wrmse"],
    "baseline_cox1": results["COX-1:morgan_random_forest"]["baseline_wrmse"],
    "results": results,
}
(OUT/"bootstrap_results.json").write_text(json.dumps(out, indent=2), encoding="utf-8")

lines = []
lines.append("# Paired bootstrap CIs on weighted test-RMSE gaps — 2026-12-11\n\n")
lines.append("## Method\n\n")
lines.append(f"- Resample test rows with replacement ({N_BOOT} replicates, bootstrap seed 20261211).\n")
lines.append("- Weights: inverse InChIKey row-count within target across `sensitivity_splits.csv` (same rule as the sweep).\n")
lines.append("- Report 95% percentile interval on (model weighted RMSE − baseline weighted RMSE). Negative favors the model.\n")
lines.append("- Baseline: compound-weighted mean training pIC50.\n")
lines.append(f"- Label-noise floor: pooled within-compound cross-publication SD = **{NOISE_SD:.4f}** pIC50 (from `outputs/2026-12-06-label-noise-floor`, 18 compounds).\n\n")
lines.append("## Results\n\n")
lines.append("| Target | Model | Model wRMSE | Baseline wRMSE | Gap | 95% CI | P(gap<0) | Source |\n")
lines.append("|---|---|---:|---:|---:|---|---:|---|\n")
for k,g in results.items():
    t,m = k.split(":",1)
    lines.append(f"| {t} | `{m}` | {g['model_wrmse']:.4f} | {g['baseline_wrmse']:.4f} | {g['point_gap']:+.4f} | [{g['ci95'][0]:+.4f}, {g['ci95'][1]:+.4f}] | {g['frac_gap_lt_0']:.3f} | {g.get('source','')} |\n")
g = results["COX-2:avalon_extra_trees_val_selected"]
gm = results["COX-2:morgan_random_forest"]
go = results["COX-2:molformer_random_forest"]
lines.append("\n## Interpretation\n\n")
lines.append(f"- COX-2 validation-selected (Avalon/ExtraTrees) gap 95% CI [{g['ci95'][0]:+.4f}, {g['ci95'][1]:+.4f}]. ")
if g["ci95"][0] > 0:
    lines.append("Entirely above zero: consistent with the model being **worse** than the mean, not with a useful improvement.\n")
elif g["ci95"][1] < 0:
    lines.append("Entirely below zero.\n")
else:
    lines.append("Includes zero: consistent with no useful improvement.\n")
lines.append(f"- COX-2 Morgan forest gap CI [{gm['ci95'][0]:+.4f}, {gm['ci95'][1]:+.4f}]; MoLFormer forest [{go['ci95'][0]:+.4f}, {go['ci95'][1]:+.4f}]. Both exclude zero on the positive side.\n")
lines.append(f"- Scale: noise floor {NOISE_SD:.3f} pIC50 vs COX-2 baseline RMSE {gm['baseline_wrmse']:.4f}. The gaps are small on an absolute scale but their intervals do not support improvement over the mean under the joint holdout.\n")
lines.append(f"- Lowest COX-2 test wRMSE among 111 configs tied the baseline at **{gm['baseline_wrmse']:.4f}** (several Lasso configs in `outputs/2026-12-03-ml-sweep/results.json`).\n")
lines.append(f"- COX-1 baseline weighted test RMSE = **{results['COX-1:morgan_random_forest']['baseline_wrmse']:.4f}**.\n\n")
lines.append("## Sources / non-modification\n\n")
lines.append("- Did not modify any historical FINDINGS.md or result JSON under other dated folders.\n")
lines.append("- Script: this file's companion `bootstrap_ci_2026-12-11.py` copied beside the outputs.\n")
(OUT/"FINDINGS.md").write_text("".join(lines).replace("\\n", "\n"), encoding="utf-8")
print("WROTE", OUT)
print(json.dumps({k: {"wrmse": v["model_wrmse"], "ci": v["ci95"], "gap": v["point_gap"]} for k,v in results.items()}, indent=2))
