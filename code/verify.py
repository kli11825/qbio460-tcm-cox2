"""Check final data/model artifacts and write an input/environment provenance manifest."""
import importlib.metadata,sys
import numpy as np
import pandas as pd
from common import *
from curate import potency

def main():
    evidence=pd.read_csv(OUT/'activity_evidence.csv');split=pd.read_csv(OUT/'benchmark_splits.csv');seeds=read(OUT/'seed_compounds.json')
    assert evidence.activity_id.is_unique
    assert not evidence[evidence.eligible].exclusion_reasons.fillna('').str.len().any()
    for r in evidence.itertuples():
        if pd.notna(r.pIC50):assert abs(r.pIC50-potency(r.value,r.units,r.relation,r.endpoint))<1e-8
    references={s['inchikey'].split('-')[0] for s in seeds}
    sensitivity=pd.read_csv(OUT/'sensitivity_splits.csv') if (OUT/'sensitivity_splits.csv').exists() else pd.DataFrame()
    for target,g in sensitivity.groupby('target') if len(sensitivity) else []:
        assert not set(g.inchikey.str.split('-').str[0])&references
        for a,b in [('train','validation'),('train','test'),('validation','test')]:
            for col in ['inchikey','scaffold','document_id','component']:
                assert not set(g[g.split==a][col])&set(g[g.split==b][col]),(target,col,a,b)
        assert min(g.groupby('split').document_id.nunique())>=3
    for target,g in split.groupby('target'):
        assert g.assay_id.nunique()==1 and g.inchikey.is_unique
        assert not set(g.inchikey.str.split('-').str[0])&references
        assert not g.scaffold.isna().any()
        for a,b in [('train','validation'),('train','test'),('validation','test')]:
            assert not set(g[g.split==a].scaffold)&set(g[g.split==b].scaffold)
            activities=lambda x:set(';'.join(g[g.split==x].activity_ids).split(';'))
            assert not activities(a)&activities(b)
        assert len(g[g.split=='train'])>=40 and min(sum(g.split=='validation'),sum(g.split=='test'))>=10
    f=np.load(OUT/'features.npz',allow_pickle=False);meta=read(OUT/'feature_metadata.json')
    assert f['morgan'].shape==(len(f['inchikeys']),2048)
    assert set(np.unique(f['morgan']))<={0,1}
    assert np.isfinite(f['morgan']).all()
    if 'molformer' in f:
        assert f['molformer'].shape==(len(f['inchikeys']),768) and np.isfinite(f['molformer']).all()
        assert meta['molformer']['frozen'] and not meta['molformer']['truncation']
        assert meta['molformer']['revision']==REVISION
        for item in read(MODEL/'download_manifest.json')['files']:
            assert digest(MODEL/item['name'])==item['sha256']
    assert {s['inchikey'] for s in seeds}|set(split.inchikey)<=set(f['inchikeys'])
    if len(sensitivity):assert set(sensitivity.inchikey)<=set(f['inchikeys'])
    versions={}
    for name in ['rdkit','torch','transformers','safetensors','numpy','pandas','scipy','scikit-learn','matplotlib','adjustText']:
        versions[name]=importlib.metadata.version(name)
    sourcepaths=list(CACHE.glob('*.json'))+[AUDIT/'matched_pilot_records.json',AUDIT/'herb_evidence_manifest.json',AUDIT/'completion_retrieval.json',AUDIT/'additional_herb_screen.json']
    manifest={'result':'passed integrity, labels, identity, scaffold/experiment separation and model-file checks',
              'not_certified':'clinical efficacy, database annotation correctness outside reviewed filters, or statistical power',
              'python':sys.version,'versions':versions,'model_revision':REVISION,'model_sha256':digest(MODEL/'model.safetensors') if (MODEL/'model.safetensors').exists() else None,
              'input_sha256':{str(p.relative_to(ROOT.parent)):digest(p) for p in sourcepaths},
              'code_sha256':{p.name:digest(p) for p in ROOT.glob('*.py')},'benchmark_rows':len(split),'sensitivity_rows':len(sensitivity),'feature_rows':len(f['inchikeys'])}
    write(OUT/'verification.json',manifest)
    import requests
    from datetime import datetime,timezone
    page_manifest=[]
    for p in sorted(CACHE.glob('activities_*.json')):
        data=read(p);url=data.get('request_url') or requests.Request('GET','https://www.ebi.ac.uk/chembl/api/data/activity.json',params=data['query']).prepare().url
        page_manifest.append({'path':p.name,'query_url':url,'page_meta':data['page_meta'],'saved_rows':len(data['activities']),
                              'retrieved_utc':data.get('retrieved_utc'),'saved_utc_from_file_mtime':datetime.fromtimestamp(p.stat().st_mtime,timezone.utc).isoformat(),
                              'time_note':'For early cache pages without per-page retrieval dates, original file save timestamps are provided; no retrieval timestamp is invented.'})
    write(OUT/'activity_page_manifest.json',page_manifest)
    (ROOT/'requirements-resolved.txt').write_text('\n'.join(k+'=='+v for k,v in versions.items())+'\n',encoding='utf-8')
    print(manifest['result'],flush=True)
if __name__=='__main__':main()
