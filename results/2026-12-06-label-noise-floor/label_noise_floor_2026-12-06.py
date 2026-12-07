"""Cross-publication label-noise floor for the pooled COX IC50 data (QBIO460).

Question answered: is the weighted-training-mean baseline (COX-2 0.9705, COX-1
1.2134 pIC50) simply the irreducible measurement-noise floor of the pooled
labels? If repeated measurements of the SAME compound in DIFFERENT publications
disagree by about one pIC50 unit, then no model could beat the mean and the
negative result is a restatement of assay heterogeneity rather than a finding
about chemistry or molecular representations.

Method: for every compound measured in more than one publication, compute the
spread of its pIC50 values across publications (one value per publication, taken
as the mean of that publication's rows for that compound). Report the pooled
within-compound standard deviation, which is the proper estimator of measurement
noise, alongside the median/mean of per-compound SDs and the ranges.

Read-only on all inputs. Writes only into this run folder.
"""
import json, time
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SPLITS = HERE / 'sensitivity_splits.csv'
METRICS = HERE / 'sensitivity_metrics.json'
OUTDIR = HERE / 'out'
OUTDIR.mkdir(exist_ok=True)

frame = pd.read_csv(SPLITS)
committed = json.loads(METRICS.read_text(encoding='utf-8'))
baselines = {r['target']: r['weighted_test_rmse'] for r in committed['results']
             if r['model'] == 'weighted_training_mean'}

report = {'generated': time.strftime('%Y-%m-%d %H:%M:%S %Z'),
          'question': 'Is the weighted-training-mean baseline just the cross-publication label-noise floor?',
          'input_file': 'outputs/sensitivity_splits.csv',
          'baseline_source': 'outputs/sensitivity_metrics.json (weighted_training_mean)',
          'units': 'pIC50 (log10 molar); 1.0 = one order of magnitude in IC50',
          'targets': {}}

for target, g in frame.groupby('target'):
    g = g.copy()
    # one value per (compound, publication)
    per_pub = g.groupby(['inchikey', 'document_id']).pIC50.mean().reset_index()
    pub_counts = per_pub.groupby('inchikey').size()
    repeated = pub_counts[pub_counts > 1]
    sub = per_pub[per_pub.inchikey.isin(repeated.index)]

    entry = {
        'rows': int(len(g)),
        'unique_compounds': int(g.inchikey.nunique()),
        'publications': int(g.document_id.nunique()),
        'compounds_in_more_than_one_publication': int(len(repeated)),
        'fraction_of_compounds_with_replication': round(float(len(repeated) / g.inchikey.nunique()), 5),
        'baseline_weighted_test_rmse': baselines.get(target),
        'pooled_label_sd_all_rows': round(float(g.pIC50.std(ddof=1)), 4),
        'test_label_sd': round(float(g[g.split == 'test'].pIC50.std(ddof=1)), 4),
    }

    if len(repeated) == 0:
        entry['status'] = 'no compound is measured in more than one publication; the cross-publication noise floor CANNOT be estimated for this target from these data'
        entry['pooled_within_compound_sd'] = None
    else:
        per_sd = sub.groupby('inchikey').pIC50.std(ddof=1).dropna()
        per_rng = sub.groupby('inchikey').pIC50.apply(lambda x: float(x.max() - x.min()))
        # pooled within-compound SD: sqrt( SS_within / df_within )
        ss, df = 0.0, 0
        for _, grp in sub.groupby('inchikey'):
            v = grp.pIC50.to_numpy()
            ss += float(((v - v.mean()) ** 2).sum())
            df += len(v) - 1
        pooled = float(np.sqrt(ss / df)) if df > 0 else None
        entry.update({
            'status': 'estimated',
            'n_compounds_used': int(len(per_sd)),
            'n_publication_level_observations': int(len(sub)),
            'degrees_of_freedom': int(df),
            'pooled_within_compound_sd': round(pooled, 4),
            'median_within_compound_sd': round(float(per_sd.median()), 4),
            'mean_within_compound_sd': round(float(per_sd.mean()), 4),
            'median_within_compound_range': round(float(per_rng.median()), 4),
            'max_within_compound_range': round(float(per_rng.max()), 4),
        })
        b = baselines.get(target)
        if b and pooled:
            entry['baseline_over_pooled_noise_sd'] = round(float(b / pooled), 3)
            # variance accounting: how much of the test spread is NOT measurement noise
            resid = entry['test_label_sd'] ** 2 - pooled ** 2
            entry['structure_attributable_sd_if_noise_is_pooled'] = (
                round(float(np.sqrt(resid)), 4) if resid > 0 else None)
            entry['interpretation'] = (
                'noise floor is BELOW the baseline, so measurement heterogeneity alone does NOT '
                'account for the whole failure to beat the mean'
                if pooled < b else
                'noise floor is AT or ABOVE the baseline, so the baseline is consistent with being '
                'the irreducible measurement floor')
        entry['caveat'] = (
            f'Estimated from only {len(per_sd)} compounds with replication across publications '
            f'({entry["fraction_of_compounds_with_replication"]*100:.1f}% of this target\'s compounds). '
            'This is a thin sample and the estimate is indicative, not decisive. Compounds that happen '
            'to be re-measured may also not be representative of the full set.')
    report['targets'][target] = entry

(OUTDIR / 'label_noise_floor.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
print(json.dumps(report, indent=2))
