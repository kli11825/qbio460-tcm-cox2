"""Normalize molecular identities and keep incompatible evidence out of potency labels."""
import collections,math,re
import numpy as np
import pandas as pd
from rdkit import Chem,RDLogger
from rdkit.Chem import Descriptors,rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold
from common import *
from retrieve import all_records
RDLogger.DisableLog('rdApp.warning')

def normalize(smiles):
    mol=Chem.MolFromSmiles(smiles or '')
    if mol is None or mol.GetNumHeavyAtoms()==0:raise ValueError('Invalid or empty SMILES')
    mol=rdMolStandardize.Cleanup(mol)
    mol=rdMolStandardize.FragmentParent(mol)
    mol=rdMolStandardize.Uncharger().uncharge(mol)
    Chem.SanitizeMol(mol)
    Chem.GetSymmSSSR(mol)
    canonical=Chem.MolToSmiles(mol,isomericSmiles=True)
    scaffold=MurckoScaffold.MurckoScaffoldSmiles(mol=mol,includeChirality=False)
    return {'smiles':canonical,'inchikey':Chem.MolToInchiKey(mol),'scaffold':scaffold or 'ACYCLIC:'+canonical,
            'molecular_weight':Descriptors.MolWt(mol),'logp':Descriptors.MolLogP(mol),'tpsa':Descriptors.TPSA(mol),
            'hbd':rdMolDescriptors.CalcNumHBD(mol),'hba':rdMolDescriptors.CalcNumHBA(mol),
            'rotatable_bonds':rdMolDescriptors.CalcNumRotatableBonds(mol),'rings':rdMolDescriptors.CalcNumRings(mol)}

def potency(value,units,relation,endpoint):
    factors={'nM':1e-9,'uM':1e-6,'M':1,'mM':1e-3}
    if relation!='=' or endpoint!='IC50' or units not in factors:return None
    try:v=float(value)*factors[units]
    except (TypeError,ValueError):return None
    return -math.log10(v) if v>0 and math.isfinite(v) else None

def seed_molecules():
    raw=read(AUDIT/'matched_pilot_records.json');meta=read(AUDIT/'completion_retrieval.json')['responses']
    links=read(AUDIT/'herb_evidence_manifest.json')['compound_herb_links'];out=[]
    for group in ['pharmaceutical_activity','candidate_constituent_activity']:
        for name,item in raw[group].items():
            mid=item['molecule_chembl_id'];s=meta.get('molecule_'+mid,{}).get('molecule_structures',{})
            out.append({'name':name,'chembl_id':mid,'source_group':'pharmaceutical' if group=='pharmaceutical_activity' else 'TCM_candidate',
                        'source_herbs':links.get(name,[]),'input_smiles':s.get('canonical_smiles')})
    for name,item in read(AUDIT/'additional_herb_screen.json').items():
        if len(item['exact_matches'])!=1:continue
        m=item['exact_matches'][0]
        out.append({'name':name,'chembl_id':m['molecule_chembl_id'],'source_group':'TCM_candidate',
                    'source_herbs':links.get(name,[]),'input_smiles':(m.get('molecule_structures') or {}).get('canonical_smiles')})
    return out

def eligibility(row,assay,document=None):
    flags=[]
    if row.get('target_organism')!='Homo sapiens':flags.append('target_not_human')
    if not assay:flags.append('missing_assay_metadata')
    if assay.get('assay_organism')!='Homo sapiens':flags.append('assay_species_not_confirmed_human')
    if assay.get('confidence_score')!=9:flags.append('target_confidence_not_9')
    if assay.get('assay_type')!='B':flags.append('not_binding_assay')
    desc=(assay.get('description') or row.get('assay_description') or '').lower()
    number='1' if row.get('target_chembl_id')==TARGETS['COX-1'] else '2'
    target_pattern=rf'\b(?:cox|pghs)[\s-]*{number}\b|cyclooxygenase[\s-]*{number}\b|prostaglandin\s+(?:g/h|endoperoxide)[\s-]+synthase[\s-]*{number}\b'
    if not re.search(target_pattern,desc):flags.append('assay_description_does_not_confirm_requested_COX_isoform')
    if 'unknown origin' in desc or 'unknown species' in desc:flags.append('assay_text_species_unresolved')
    cellular=['whole blood','whole-blood','platelet','lps','mast cell','cell viability','expression','homogenate','microsom','macrophage','cellular']
    if any(s in desc for s in cellular):flags.append('cellular_or_mixed_assay_context')
    if assay.get('assay_cell_type') and 'recombinant' not in desc:flags.append('cell_type_context')
    if len(desc)<25:flags.append('insufficient_assay_description')
    if row.get('potential_duplicate'):flags.append('potential_reused_measurement')
    if row.get('data_validity_comment'):flags.append('database_validity_flag')
    if row.get('standard_flag')!=1:flags.append('not_standardized_measurement')
    if row.get('document_chembl_id')=='CHEMBL1151260':flags.append('secondary_compilation')
    if document:
        title=(document.get('title') or '').lower()
        if re.search(r'\breview\b|recent advances|\boverview\b|\bperspective',title):flags.append('review_source_requires_original_experiment')
        if re.search(r'\bqsar\b|quantitative structure.activity',title):flags.append('secondary_QSAR_source_requires_original_experiment')
    else:flags.append('missing_document_metadata')
    if potency(row.get('standard_value'),row.get('standard_units'),row.get('standard_relation'),row.get('standard_type')) is None:flags.append('not_exact_molar_IC50')
    return flags

def main():
    assays=read(CACHE/'assays.json') if (CACHE/'assays.json').exists() else {}
    documents=read(CACHE/'documents.json') if (CACHE/'documents.json').exists() else {}
    molecules={};bad=[];seed=[]
    for x in seed_molecules():
        try:info=normalize(x['input_smiles']);molecules[x['chembl_id']]=info;seed.append({**x,**info})
        except Exception as e:bad.append({'chembl_id':x['chembl_id'],'error':str(e)})
    rows=[]
    original_flags={str(x['activity_id']):x.get('review_flags',[]) for x in read(AUDIT/'curated_pilot.json')['records']}
    for r in all_records():
        mid=r['molecule_chembl_id']
        if mid not in molecules:
            try:molecules[mid]=normalize(r.get('canonical_smiles'))
            except Exception as e:bad.append({'chembl_id':mid,'error':str(e)});continue
        a=assays.get(r.get('assay_chembl_id'),{});doc=documents.get(r.get('document_chembl_id'))
        flags=eligibility(r,a,doc)
        if any('46uM' in s for s in original_flags.get(str(r['activity_id']),[])):flags.append('wogonin_original_species_provenance_unresolved')
        rows.append({'activity_id':r['activity_id'],'chembl_id':mid,**molecules[mid],
                     'target':next((k for k,v in TARGETS.items() if v==r.get('target_chembl_id')),'unknown'),
                     'assay_id':r.get('assay_chembl_id'),'document_id':r.get('document_chembl_id'),'source_title':(doc or {}).get('title'),'source_doi':(doc or {}).get('doi'),
                     'source_record_id':r.get('record_id'),'endpoint':r.get('standard_type'),'relation':r.get('standard_relation'),
                     'value':r.get('standard_value'),'units':r.get('standard_units'),
                     'pIC50':potency(r.get('standard_value'),r.get('standard_units'),r.get('standard_relation'),r.get('standard_type')),
                     'eligible':not flags,'exclusion_reasons':';'.join(flags),'assay_description':a.get('description',r.get('assay_description',''))})
    frame=pd.DataFrame(rows).drop_duplicates('activity_id')
    expkey=['inchikey','assay_id','document_id','source_record_id','endpoint','relation','value','units']
    before=len(frame);dupes=frame[frame.duplicated(expkey,keep='first')];frame=frame.drop_duplicates(expkey)
    frame.to_csv(OUT/'activity_evidence.csv',index=False);dupes.to_csv(OUT/'removed_duplicate_experiments.csv',index=False)
    write(OUT/'seed_compounds.json',seed)
    pd.DataFrame([{**v,'chembl_id':k} for k,v in molecules.items()]).to_csv(OUT/'compound_structures.csv',index=False)
    selected=frame[frame.eligible].copy();aggregated=[]
    for (target,assay,key),g in selected.groupby(['target','assay_id','inchikey']):
        spread=float(g.pIC50.max()-g.pIC50.min())
        if spread>1:continue
        x=g.iloc[0].to_dict();x.update({'pIC50':float(g.pIC50.median()),'measurement_count':len(g),
                                      'pIC50_range':spread,'activity_ids':';'.join(map(str,g.activity_id))})
        aggregated.append(x)
    pd.DataFrame(aggregated,columns=list(frame.columns)+['measurement_count','pIC50_range','activity_ids']).to_csv(OUT/'assay_compound_labels.csv',index=False)
    counts=collections.Counter(reason for r in rows for reason in r['exclusion_reasons'].split(';') if reason)
    summary={'raw_unique_activity_ids':before,'deduplicated_experiments':len(frame),'exact_experiment_duplicates_removed':len(dupes),
             'unique_standardized_structures':len({v['inchikey'] for v in molecules.values()}),'seed_compounds':len(seed),
             'eligible_measurements':len(selected),'assay_compound_labels':len(aggregated),'exclusion_reason_counts':dict(counts),
             'normalization_errors':bad,'source_sampling':'Historical first pages plus bounded exact-IC50 pages ordered by activity_id. Not an unbiased sample.',
             'normalization':'RDKit Cleanup, FragmentParent, Uncharger; retain original seed SMILES and standardized isomeric SMILES. Tautomers are not pooled.',
             'aggregation':'Median only within same assay and standardized molecule; exclude >1 pIC50 range; never aggregate across assays.'}
    write(OUT/'curation_summary.json',summary)
    print(json.dumps(summary,indent=2)[:5000],flush=True)

if __name__=='__main__':main()
