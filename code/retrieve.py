"""Bounded ChEMBL retrieval. Source pages stay sampled; no whole database dump."""
import argparse,concurrent.futures,json,time
from datetime import datetime,timezone
import requests
from common import *
BASE='https://www.ebi.ac.uk/chembl/api/data/'
FIELDS=['activity_id','record_id','molecule_chembl_id','canonical_smiles','target_chembl_id','target_organism','assay_chembl_id','assay_type','assay_description','bao_label','standard_type','standard_relation','standard_value','standard_units','standard_flag','data_validity_comment','potential_duplicate','document_chembl_id','document_year']
LOG=read(CACHE/'access_log.json') if (CACHE/'access_log.json').exists() else []
def get(resource,params):
    url=BASE+resource+'.json'
    for attempt in (1,2):
        try:
            with requests.get(url,params=params,timeout=(10,40),stream=True) as r:
                r.raise_for_status();body=bytearray()
                for chunk in r.iter_content(65536):
                    body.extend(chunk)
                    if len(body)>3_000_000:raise ValueError('3 MB response cap')
                LOG.append({'url':r.url,'utc':datetime.now(timezone.utc).isoformat(),'status':r.status_code,'bytes':len(body),'attempt':attempt})
                return json.loads(body)
        except Exception as e:
            LOG.append({'url':url,'params':params,'attempt':attempt,'error':str(e)})
            transient=isinstance(e,(requests.ConnectionError,requests.Timeout)) or isinstance(e,requests.HTTPError) and e.response.status_code>=500
            if attempt==1 and transient:time.sleep(1);continue
            raise

def audit_records():
    records=[]
    for f in ['cox1_activity_sample.json','cox2_activity_sample.json']:
        records.extend(read(AUDIT/f)['sampled_records'])
    d=read(AUDIT/'matched_pilot_records.json')
    for group in ['pharmaceutical_activity','candidate_constituent_activity']:
        for v in d[group].values():
            for x in v['targets'].values():records.extend(x['records'])
    return records

def all_records():
    rows=audit_records()
    for p in sorted(CACHE.glob('activities_*.json')):rows.extend(read(p)['activities'])
    byid={str(x['activity_id']):x for x in rows}
    return list(byid.values())

def fetch(max_records=3000):
    try:
        write(CACHE/'chembl_status.json',get('status',{}))
        for label,tid in TARGETS.items():
            for offset in range(0,max_records,500):
                path=CACHE/f'activities_{tid}_{offset:05}.json'
                if path.exists():continue
                params={'target_chembl_id':tid,'standard_type':'IC50','standard_relation':'=','standard_units':'nM','limit':min(500,max_records-offset),'offset':offset,'order_by':'activity_id'}
                d=get('activity',params)
                write(path,{'query':params,'retrieved_utc':datetime.now(timezone.utc).isoformat(),'request_url':requests.Request('GET',BASE+'activity.json',params=params).prepare().url,'page_meta':d['page_meta'],'activities':[{k:r.get(k) for k in FIELDS} for r in d['activities']]})
                print(label,offset,len(d['activities']),'of',d['page_meta']['total_count'],flush=True)
                if not d['page_meta']['next']:break
        ids=sorted({r['assay_chembl_id'] for r in all_records() if r.get('assay_chembl_id')})
        assays=read(CACHE/'assays.json') if (CACHE/'assays.json').exists() else {}
        saved=read(AUDIT/'completion_retrieval.json')['responses']['assays'].get('assays',[])
        assays.update({r['assay_chembl_id']:r for r in saved})
        missing=[i for i in ids if i not in assays]
        jobs=[missing[i:i+50] for i in range(0,len(missing),50)]
        def chunk_get(chunk):return get('assay',{'assay_chembl_id__in':','.join(chunk),'limit':100}).get('assays',[])
        with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
            for records in ex.map(chunk_get,jobs):
                assays.update({r['assay_chembl_id']:r for r in records})
                write(CACHE/'assays.json',assays)
        docids=sorted({r['document_chembl_id'] for r in all_records() if r.get('document_chembl_id')})
        documents=read(CACHE/'documents.json') if (CACHE/'documents.json').exists() else {}
        docmissing=[i for i in docids if i not in documents]
        docjobs=[docmissing[i:i+50] for i in range(0,len(docmissing),50)]
        def doc_get(chunk):return get('document',{'document_chembl_id__in':','.join(chunk),'limit':100}).get('documents',[])
        with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
            for records in ex.map(doc_get,docjobs):
                documents.update({r['document_chembl_id']:{k:r.get(k) for k in ['document_chembl_id','title','authors','doi','pubmed_id','year','journal','doc_type']} for r in records})
                write(CACHE/'documents.json',documents)
        print('Unique activity IDs',len(all_records()),'assays',len(assays),flush=True)
    finally:write(CACHE/'access_log.json',LOG)

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--max-records',type=int,default=3000);args=a.parse_args()
    if not 500<=args.max_records<=10000:raise SystemExit('Use 500 to 10000 records per target.')
    fetch(args.max_records)
