"""Cross-study sensitivity only: joint publication+scaffold components prevent leakage.

Assay rows remain distinct. Repeated compounds are downweighted, not averaged across
assays. This is a heterogeneous experimental-data analysis, not a calibrated assay.
"""
import collections
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from common import *
from benchmark import scaffold_split,scores,intervals

def components(frame):
    parent={}
    def root(x):
        parent.setdefault(x,x)
        if parent[x]!=x:parent[x]=root(parent[x])
        return parent[x]
    def join(a,b):parent[root(a)]=root(b)
    for r in frame.itertuples():join('scaffold:'+r.scaffold,'document:'+r.document_id)
    return [root('scaffold:'+s) for s in frame.scaffold]

def plan():
    labels=pd.read_csv(OUT/'assay_compound_labels.csv');seedkeys={s['inchikey'].split('-')[0] for s in read(OUT/'seed_compounds.json')}
    labels=labels[~labels.inchikey.str.split('-').str[0].isin(seedkeys)].copy()
    chosen=[];status=[]
    for target,g in labels.groupby('target'):
        g=g.sort_values(['inchikey','assay_id']).reset_index(drop=True);g['component']=components(g)
        counts=g.component.value_counts();entry={'target':target,'rows':len(g),'unique_compounds':g.inchikey.nunique(),
          'publications':g.document_id.nunique(),'joint_components':g.component.nunique(),'largest_component_rows':int(counts.iloc[0])}
        if len(counts)<6:entry['status']='insufficient_independent_components';status.append(entry);continue
        tr,va,te=scaffold_split(g.component.to_numpy());g['split']='';g.loc[tr,'split']='train';g.loc[va,'split']='validation';g.loc[te,'split']='test'
        diagnostics={name:{'rows':len(x),'compounds':x.inchikey.nunique(),'scaffolds':x.scaffold.nunique(),'publications':x.document_id.nunique(),'labels':x.pIC50.nunique()} for name,x in g.groupby('split')}
        entry['split_diagnostics']=diagnostics
        valid=all(diagnostics[n]['compounds']>=minimum and diagnostics[n]['publications']>=3 and diagnostics[n]['labels']>=3 for n,minimum in [('train',80),('validation',20),('test',20)])
        entry['status']='planned' if valid else 'fixed_joint_split_does_not_meet_minimums'
        if valid:chosen.extend(g.to_dict('records'))
        status.append(entry)
    pd.DataFrame(chosen,columns=list(labels.columns)+['component','split']).to_csv(OUT/'sensitivity_splits.csv',index=False)
    write(OUT/'sensitivity_plan.json',{'analysis':'exploratory cross-study sensitivity, not single-assay validation',
          'protocol':'Human exact IC50 rows passing species/context/target/source guards. Retain separate assay labels. Whole connected components of publication and Murcko scaffold allocated greedily without labels. All seed connectivity identities excluded. Require >=80/20/20 unique compounds and >=3 documents/label values in each split.',
          'assay_heterogeneity':'Residual lab, substrate concentration, protocol and assay effects are not removed; do not interpret predictions as calibrated target potency.',
          'targets':status})
    print(json.dumps(status,indent=2),flush=True)

def weighted_rmse(y,p,w):return float(np.sqrt(np.average((y-p)**2,weights=w)))

def main():
    frame=pd.read_csv(OUT/'sensitivity_splits.csv');f=np.load(OUT/'features.npz',allow_pickle=False);idx={k:i for i,k in enumerate(f['inchikeys'])}
    output=[];predictions=[];seed_predictions=[]
    seeds=read(OUT/'seed_compounds.json')
    for target,g in frame.groupby('target'):
        train=g.split.to_numpy()=='train';val=g.split.to_numpy()=='validation';test=g.split.to_numpy()=='test';y=g.pIC50.to_numpy()
        w=(1/g.groupby('inchikey').inchikey.transform('size')).to_numpy()
        baseline=np.full(sum(test),np.average(y[train],weights=w[train]))
        output.append({'target':target,'model':'weighted_training_mean','weighted_test_rmse':weighted_rmse(y[test],baseline,w[test]),'test':scores(y[test],baseline)})
        for name in ['morgan','molformer']:
            if name not in f:continue
            X=f[name][[idx[k] for k in g.inchikey]];candidates=[]
            for depth in [8,None]:
                rf=RandomForestRegressor(n_estimators=200,min_samples_leaf=2,max_depth=depth,max_features=.5,n_jobs=1,random_state=SEED)
                rf.fit(X[train],y[train],sample_weight=w[train]);vrmse=weighted_rmse(y[val],rf.predict(X[val]),w[val]);candidates.append((vrmse,depth,rf))
            best=min(candidates,key=lambda x:x[0]);p=best[2].predict(X[test])
            ci=intervals(y[test],p,g.component.to_numpy()[test])
            if 'method' in ci:ci['method']='300 joint publication-scaffold component bootstrap resamples; exploratory'
            output.append({'target':target,'model':name+'_random_forest','max_depth':best[1],'weighted_validation_rmse':best[0],
                           'weighted_test_rmse':weighted_rmse(y[test],p,w[test]),'test':scores(y[test],p),
                           'unweighted_row_metric_intervals':ci,'training_compounds':g[train].inchikey.nunique(),
                           'validation_compounds':g[val].inchikey.nunique(),'test_compounds':g[test].inchikey.nunique()})
            import joblib
            joblib.dump(best[2],OUT/(target.replace('-','')+'_sensitivity_'+name+'_forest.joblib'),compress=3)
            train_fp=f['morgan'][[idx[k] for k in g[train].inchikey]].astype(bool)
            for s in seeds:
                si=idx[s['inchikey']];sf=f['morgan'][si].astype(bool)
                intersection=np.logical_and(train_fp,sf).sum(axis=1);union=np.logical_or(train_fp,sf).sum(axis=1)
                maximum=float(np.max(intersection/np.maximum(union,1)))
                seed_predictions.append({'target':target,'model':name,'compound':s['name'],'source_group':s['source_group'],
                      'predicted_pIC50':float(best[2].predict(f[name][si:si+1])[0]),'max_training_morgan_tanimoto':maximum,
                      'low_similarity_warning':maximum<.3,'interpretation':'cross-study sensitivity extrapolation; not assay-calibrated potency or experimental validation'})
            for (_,r),v in zip(g[test].iterrows(),p):predictions.append({'target':target,'model':name,'inchikey':r.inchikey,'assay_id':r.assay_id,'document_id':r.document_id,'measured_pIC50':r.pIC50,'predicted_pIC50':float(v),'weight':float(1/sum(g[test].inchikey==r.inchikey))})
    baselines={m['target']:m['weighted_test_rmse'] for m in output if m['model']=='weighted_training_mean'}
    for m in output:
        if m['model']!='weighted_training_mean':m['beat_mean_baseline_on_this_split']=m['weighted_test_rmse']<baselines[m['target']]
    comparison={(m['target'],m['model'].replace('_random_forest','')):m for m in output if m['model']!='weighted_training_mean'}
    for r in seed_predictions:
        m=comparison[(r['target'],r['model'])]
        r['model_beat_mean_baseline_on_this_split']=m['beat_mean_baseline_on_this_split']
        r['model_test_spearman']=m['test']['spearman']
        if not m['beat_mean_baseline_on_this_split']:r['interpretation']='unreliable exploratory output: model failed mean baseline; not evidence for potency or efficacy'
    write(OUT/'sensitivity_metrics.json',{'analysis':'cross-study sensitivity; not matched TCM validation or calibrated potency','results':output})
    pd.DataFrame(predictions).to_csv(OUT/'sensitivity_held_out_predictions.csv',index=False)
    pd.DataFrame(seed_predictions).to_csv(OUT/'sensitivity_exploratory_seed_predictions.csv',index=False)
    print(json.dumps(output,indent=2),flush=True)

if __name__=='__main__':
    import sys
    plan() if '--plan' in sys.argv else main()
