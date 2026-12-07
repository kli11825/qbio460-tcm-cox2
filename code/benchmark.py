"""Single-assay, scaffold-held-out model comparison; no cross-assay potency pooling."""
import collections,json,math
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupShuffleSplit
from sklearn.ensemble import RandomForestRegressor
from scipy.stats import spearmanr
from common import *

def scaffold_split(scaffolds):
    """Label-blind greedy balancing by molecule counts, keeping whole scaffolds together."""
    groups=collections.defaultdict(list)
    for i,s in enumerate(scaffolds):groups[s].append(i)
    items=list(sorted(groups.items()));rng=np.random.default_rng(SEED);rng.shuffle(items)
    items.sort(key=lambda x:-len(x[1]))
    desired=np.array([.6,.2,.2])*len(scaffolds);parts=[[],[],[]]
    for _,indices in items:
        slot=int(np.argmin(np.array([len(p) for p in parts])/desired));parts[slot].extend(indices)
    return tuple(np.array(sorted(p),dtype=int) for p in parts)

def plan():
    labels=pd.read_csv(OUT/'assay_compound_labels.csv');seeds=read(OUT/'seed_compounds.json')
    held_out={s['inchikey'].split('-')[0] for s in seeds}
    labels=labels[~labels.inchikey.str.split('-').str[0].isin(held_out)]
    chosen=[];status=[]
    for target in TARGETS:
        cohorts=[]
        for assay,g in labels[labels.target==target].groupby('assay_id'):
            cohorts.append((len(g),g.scaffold.nunique(),assay,g.copy()))
        cohorts.sort(key=lambda x:(-x[0],x[2]))
        available=[{'assay_id':a,'compounds':n,'scaffolds':s} for n,s,a,g in cohorts]
        valid=[(n,s,a,g) for n,s,a,g in cohorts if n>=80 and s>=8]
        if not valid:
            status.append({'target':target,'status':'insufficient_single_assay_data','cohorts':available});continue
        rejected=[];usable=False
        for n,s,assay,g in valid:
            g=g.sort_values('inchikey').reset_index(drop=True)
            train,val,test=scaffold_split(g.scaffold.to_numpy())
            if len(train)>=40 and min(len(val),len(test))>=10:
                usable=True;break
            rejected.append({'assay_id':assay,'counts':[len(train),len(val),len(test)],'reason':'fixed split needs >=40 train and >=10 validation/test compounds'})
        if not usable:
            status.append({'target':target,'status':'fixed_scaffold_split_too_small','rejected':rejected,'cohorts':available});continue
        g['split']='';g.loc[train,'split']='train';g.loc[val,'split']='validation';g.loc[test,'split']='test'
        chosen.extend(g.to_dict('records'))
        status.append({'target':target,'status':'planned','assay_id':assay,'compounds':n,'scaffolds':s,
                       'split_counts':g.split.value_counts().to_dict(),'document_ids':sorted(g.document_id.unique().tolist()),'rejected_larger_cohorts':rejected,'cohorts':available})
    write(OUT/'benchmark_plan.json',{'seed':SEED,'cohort_rule':'Largest single human enzyme assay with >=80 non-reference compounds and >=8 Murcko scaffolds whose fixed split has >=40 train and >=10 validation/test compounds; no label/performance-based cohort choice or seed search. All seed/reference molecules excluded.',
                                   'split_method':'Greedy whole-scaffold allocation targeting 60/20/20 molecule counts, largest scaffold first; seeded tie order. Selected after inspecting group sizes but before any model fitting or score calculation. Random group splits produced severely imbalanced partitions.',
                                   'scope':'Within-assay generalization to held-out scaffolds, not independent-publication replication or clinical validation.','targets':status})
    columns=list(labels.columns)+['split']
    pd.DataFrame(chosen,columns=columns).to_csv(OUT/'benchmark_splits.csv',index=False)
    print(json.dumps([{k:v for k,v in x.items() if k!='cohorts'} for x in status],indent=2),flush=True)

def scores(y,p):
    corr=float(spearmanr(y,p).statistic) if np.std(y)>1e-12 and np.std(p)>1e-12 else None
    return {'rmse':float(np.sqrt(np.mean((np.asarray(y)-p)**2))),'spearman':corr if corr is None or math.isfinite(corr) else None}

def intervals(y,p,groups):
    rng=np.random.default_rng(SEED);unique=np.unique(groups);ms=[];cs=[]
    if len(unique)<3:return {'status':'too_few_test_scaffolds'}
    for _ in range(300):
        sampled=rng.choice(unique,size=len(unique),replace=True);idx=np.concatenate([np.where(groups==s)[0] for s in sampled])
        m=scores(np.asarray(y)[idx],np.asarray(p)[idx]);ms.append(m['rmse'])
        if m['spearman'] is not None:cs.append(m['spearman'])
    return {'method':'300 scaffold-bootstrap resamples; exploratory with small scaffold counts',
            'rmse_95_percentile':[float(x) for x in np.percentile(ms,[2.5,97.5])],
            'spearman_95_percentile':[float(x) for x in np.percentile(cs,[2.5,97.5])] if cs else None}

def main():
    frame=pd.read_csv(OUT/'benchmark_splits.csv')
    feats=np.load(OUT/'features.npz',allow_pickle=False);idx={k:i for i,k in enumerate(feats['inchikeys'])}
    seeds=read(OUT/'seed_compounds.json');models=[];predictions=[];testrows=[]
    seedidx=[idx[s['inchikey']] for s in seeds];fingerprints=feats['morgan'].astype(bool)
    for target,g in frame.groupby('target'):
        matrices={name:feats[name][[idx[k] for k in g.inchikey]] for name in ['morgan','molformer'] if name in feats}
        tr=np.where(g.split.to_numpy()=='train')[0];va=np.where(g.split.to_numpy()=='validation')[0];te=np.where(g.split.to_numpy()=='test')[0]
        y=g.pIC50.to_numpy()
        if any(len(np.unique(y[part]))<3 or g.iloc[part].scaffold.nunique()<2 for part in [tr,va,te]):
            raise ValueError('Degenerate label/scaffold diversity: reject this cohort before training; do not change split seeds to improve scores.')
        baseline=np.full(len(te),y[tr].mean())
        models.append({'target':target,'assay_id':g.assay_id.iloc[0],'model':'training_mean','test':scores(y[te],baseline),'intervals':intervals(y[te],baseline,g.scaffold.to_numpy()[te])})
        for name,X in matrices.items():
            if not np.isfinite(X).all():raise ValueError('Nonfinite features in benchmark; no silent truncation or imputation')
            candidates=[]
            for depth in [8,None]:
                rf=RandomForestRegressor(n_estimators=200,max_depth=depth,min_samples_leaf=2,max_features=.5,random_state=SEED,n_jobs=1)
                rf.fit(X[tr],y[tr]);vm=scores(y[va],rf.predict(X[va]));candidates.append((vm['rmse'],depth,rf,vm))
            chosen=min(candidates,key=lambda a:a[0]);rf=chosen[2]
            # Keep final training membership fixed; validation selects depth, test remains untouched.
            p=rf.predict(X[te]);m={'target':target,'assay_id':g.assay_id.iloc[0],'model':name+'_random_forest',
                                 'max_depth':chosen[1],'n_estimators':200,'training_compounds':len(tr),'validation_compounds':len(va),'test_compounds':len(te),
                                 'validation':chosen[3],'test':scores(y[te],p),'intervals':intervals(y[te],p,g.scaffold.to_numpy()[te])}
            models.append(m)
            for i,pred in zip(te,p):testrows.append({'target':target,'assay_id':g.assay_id.iloc[0],'model':name,'inchikey':g.iloc[i].inchikey,'measured_pIC50':y[i],'predicted_pIC50':float(pred)})
            allX=feats[name];trainidx=[idx[k] for k in g.iloc[tr].inchikey]
            for s,si in zip(seeds,seedidx):
                if not np.isfinite(allX[si]).all():continue
                inter=np.logical_and(fingerprints[trainidx],fingerprints[si]).sum(axis=1)
                union=np.logical_or(fingerprints[trainidx],fingerprints[si]).sum(axis=1)
                maxsim=float(np.max(inter/np.maximum(union,1)))
                predictions.append({'target':target,'assay_id':g.assay_id.iloc[0],'model':name,'name':s['name'],'source_group':s['source_group'],
                                    'predicted_pIC50':float(rf.predict(allX[si:si+1])[0]),'max_training_morgan_tanimoto':maxsim,
                                    'low_similarity_warning':maxsim<.3,'interpretation':'exploratory single-assay extrapolation; not experimental validation'})
            import joblib
            joblib.dump(rf,OUT/(target.replace('-','')+'_'+name+'_forest.joblib'),compress=3)
    write(OUT/'model_metrics.json',{'results':models,'status':'exploratory_benchmark' if models else 'no_valid_primary_single_assay_benchmark',
                                  'test_reuse_policy':'One fixed split; no tuning or selection on test metrics.','calibration':'Confidence intervals describe scaffold resampling only; RF predictions are not calibrated biological certainty.'})
    pd.DataFrame(predictions).to_csv(OUT/'exploratory_predictions.csv',index=False)
    pd.DataFrame(testrows).to_csv(OUT/'held_out_predictions.csv',index=False)
    print(json.dumps(models,indent=2),flush=True)

if __name__=='__main__':
    import sys
    plan() if '--plan' in sys.argv else main()
