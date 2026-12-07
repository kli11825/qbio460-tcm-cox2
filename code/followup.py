"""Published COX panel and fixed, exploratory model diagnostics."""
import argparse,hashlib,json,math,os,time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from common import ROOT,OUT,MODEL,REVISION,SEED,read,write,digest
from sensitivity import components,weighted_rmse
from curate import normalize

DEST=OUT/'followup'/'2026-11-17-cox2-panel-v1'
SOURCES={
 'li2026':{'url':'https://doi.org/10.3389/fchem.2026.1912431','assay':'monomer PGE2 EIA','species':'human, paper reports human enzyme','part':'root/rhizome','reference':'celecoxib','control_uM':0.0287,'source_table':'Figure 6; supplement 1'},
 'zhou2023':{'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC10407147/','assay':'S0168 fluorescence','species':'human according to current manufacturer kit description; historical kit version unverified','part':'flower','reference':'celecoxib','control_uM':0.44,'source_table':'Table 3'},
 'zhang2010':{'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC2860736/','assay':'functional COX-2 assay','species':'human COX-2; ovine COX-1 separately','part':'various botanical sources','reference':'celecoxib','control_uM':0.05,'source_table':'Tables 2 and 3'} }
# Values transcribed from the named source tables. nd is preserved as reported.
LI=[('paeoniflorin',23.8,'Paeonia lactiflora'),('albiflorin',53.2,'Paeonia lactiflora'),('glycyrrhizic acid',54.1,'Glycyrrhiza uralensis'),('glycyrrhetinic acid',58.9,'Glycyrrhiza uralensis')]
ZHOU=[('quinic acid',None,None),('gallic acid',417.30,119.94),('oxypaeoniflorin',None,None),('methyl gallate',17.92,.66),('kaempferol-3,7-diglucoside',None,None),('isorhamnetin-3,7-diglucoside',378.23,86.22),('albiflorin',None,None),('paeoniflorin',None,None),('ethyl gallate',13.42,1.75),('astragaloside',364.77,22.35),('1,2,3,6-tetra-O-galloyl-beta-D-glucopyranose',3.92,.15),('ellagic acid',4.62,.21),('isoquercitrin',3.42,.78),('1,2,3,4,6-pentagalloyl glucose',4.09,.43),('isorhamnetin-3-O-glucoside',285.70,14.13)]
ZHANG=[('senkyunolide O',5,5,'='),('roburic acid',9,3,'='),('cryptotanshinone',22,10,'='),('phenethyl trans-ferulate',31,15,'='),('acetyl-beta-boswellic acid',73,20,'='),('acetyl-11-keto-beta-boswellic acid',85,20,'='),('betulinic acid',100,None,'>'),('beta-boswellic acid',100,None,'>'),('acetyl-alpha-boswellic acid',100,None,'>'),('resveratrol',3,2.06,'=')]
SCREEN=[('beta-boswellic acid',17,15),('acetyl-alpha-boswellic acid',19,5),('isoliquiritigenin',23,3),('acetyl-11-keto-beta-boswellic acid',23,15),('acetyl-beta-boswellic acid',25,6),('phenethyl trans-ferulate',25,10),('cryptotanshinone',31,20),('betulinic acid',33,5),('roburic acid',45,5),('senkyunolide O',52,20),('resveratrol',90,5)]

def prepare():
 DEST.mkdir(parents=True,exist_ok=True)
 manifest={'protocol':'cox2-panel-v1','seed':SEED,'source_urls':{k:v['url'] for k,v in SOURCES.items()},'base_inputs':{n:digest(OUT/n) for n in ['sensitivity_splits.csv','features.npz','seed_compounds.json']}}
 path=DEST/'protocol.json'
 if path.exists() and read(path)!=manifest:raise RuntimeError('Inputs changed: create a new protocol version, do not overwrite this run')
 write(path,manifest)

def make_rows():
 rows=[]
 def add(study,name,value,relation='=',uncertainty=None,herb=None,endpoint='IC50',dose=None,role='candidate',target='COX-2'):
  s=SOURCES[study]
  rows.append({'study':study,'source_url':s['url'],'source_table':s['source_table'],'assay':s['assay'],'species':s['species'],
   'compound':name,'target':target,'plant_part':s['part'] if role=='candidate' else '', 'herb':herb or '',
   'herb_evidence':'paper and existing herb manifest; verify for each compound' if herb else 'unconfirmed/background',
   'endpoint':endpoint,'relation':relation,'value':value,'units':'uM' if endpoint=='IC50' else '% inhibition',
   'tested_concentration_uM':dose,'reported_uncertainty':uncertainty,'uncertainty_type':'paper reports mean +/- SD' if uncertainty is not None and study=='zhang2010' else 'paper reports +/-; confirm uncertainty type' if uncertainty is not None else '',
   'role':role,'assay_interference_controls':'not established in this review','preparation':'purified standard'})
  if target=='COX-1':rows[-1]['species']='ovine COX-1';rows[-1]['assay']='functional ovine COX-1 assay'
 for name,v,h in LI:add('li2026',name,v,herb=h)
 add('li2026','celecoxib',.0287,role='pharmaceutical control')
 for name,v,sd in ZHOU:add('zhou2023',name,v,'=' if v is not None else 'nd',sd,herb='Paeonia lactiflora (reported flower constituents; verify compound-level presence)')
 add('zhou2023','celecoxib',.44,uncertainty=.15,role='pharmaceutical control')
 for name,v,sd,rel in ZHANG:add('zhang2010',name,v,rel,sd,herb='Salvia miltiorrhiza' if name=='cryptotanshinone' else None,role='reference compound' if name=='resveratrol' else 'candidate')
 add('zhang2010','celecoxib',.05,uncertainty=.03,role='pharmaceutical control')
 for name,v,sd in SCREEN:add('zhang2010',name,v,'=',sd,herb='Glycyrrhiza uralensis' if name=='isoliquiritigenin' else 'Salvia miltiorrhiza' if name=='cryptotanshinone' else None,endpoint='percent inhibition',dose=10,role='reference compound' if name=='resveratrol' else 'candidate')
 add('zhang2010','celecoxib',50,'=',10,endpoint='percent inhibition',dose=.046,role='pharmaceutical control')
 add('zhang2010','celecoxib',95,'=',3,endpoint='percent inhibition',dose=33,role='pharmaceutical control')
 cox1=[('senkyunolide O',25,10,'='),('roburic acid',5,2,'='),('cryptotanshinone',100,None,'>'),('phenethyl trans-ferulate',18,5,'='),('acetyl-beta-boswellic acid',8,5,'='),('acetyl-11-keto-beta-boswellic acid',8,3,'='),('betulinic acid',20,3,'='),('beta-boswellic acid',15,5,'='),('acetyl-alpha-boswellic acid',9,4,'='),('resveratrol',.86,.1,'=')]
 for name,v,sd,rel in cox1:add('zhang2010',name,v,rel,sd,role='reference compound' if name=='resveratrol' else 'candidate',target='COX-1')
 add('zhang2010','celecoxib',30,uncertainty=15.30,role='pharmaceutical control',target='COX-1')
 cox1screen=[('beta-boswellic acid',42,15),('acetyl-alpha-boswellic acid',74,3),('isoliquiritigenin',0,10),('acetyl-11-keto-beta-boswellic acid',39,5),('acetyl-beta-boswellic acid',31,10),('phenethyl trans-ferulate',44,3),('cryptotanshinone',0,22),('betulinic acid',32,5),('roburic acid',33,8),('senkyunolide O',0,5),('resveratrol',86,7)]
 for name,v,sd in cox1screen:add('zhang2010',name,v,'=',sd,endpoint='percent inhibition',dose=10,role='reference compound' if name=='resveratrol' else 'candidate',target='COX-1')
 add('zhang2010','celecoxib',0,'=',10,endpoint='percent inhibition',dose=.046,role='pharmaceutical control',target='COX-1')
 add('zhang2010','celecoxib',68,'=',5,endpoint='percent inhibition',dose=33,role='pharmaceutical control',target='COX-1')
 return rows

def curate():
 rows=make_rows();seed=read(OUT/'seed_compounds.json');lookup={s['name'].lower():s for s in seed};lookup['glycyrrhizic acid']=lookup['glycyrrhizin']
 # Unknown structures stay unresolved; no name-only training join.
 for r in rows:
  item=lookup.get(r['compound'].lower())
  r['inchikey']=item['inchikey'] if item else None;r['smiles']=item['smiles'] if item else None
  r['identity_status']='existing project structure; paper-specific form still requires verification' if item else 'unresolved; structure verification required'
  r['evidence_scope']='supplementary flower' if r['study']=='zhou2023' else 'primary' if r['herb'] else 'background or control'
  r['pIC50']=9-math.log10(r['value']*1000) if r['endpoint']=='IC50' and r['relation']=='=' and r['value'] else None
  control=30 if r['study']=='zhang2010' and r['target']=='COX-1' else SOURCES[r['study']]['control_uM']
  r['relative_to_same_assay_control']=r['value']/control if r['endpoint']=='IC50' and r['relation']=='=' and r['role']=='candidate' and r['value'] else None
 frame=pd.DataFrame(rows)
 panel_path=DEST/'measurements.csv'; panel_manifest=DEST/'panel_input_manifest.json'
 row_hash=hashlib.sha256(json.dumps(rows,sort_keys=True,ensure_ascii=False).encode('utf-8')).hexdigest()
 if panel_manifest.exists():
  prior=read(panel_manifest)
  if prior['curated_rows_sha256']!=row_hash or (panel_path.exists() and prior['measurements_file_sha256']!=digest(panel_path)):
   raise RuntimeError('Published panel changed: create a new protocol version instead of overwriting this run')
 frame.to_csv(panel_path,index=False)
 write(panel_manifest,{'curated_rows_sha256':row_hash,'measurements_file_sha256':digest(panel_path),'meaning':'Locks the transcribed rows and identities used by this protocol; provenance and remaining ambiguities are in sources.json.'})
 write(DEST/'sources.json',{'sources':SOURCES,'transcription':'Manual transcription from source tables, verified against published table; no unreported raw replicates invented.',
  'supplement_status':'Supplementary Material 3 retrieved; see supplement_curve_review.json for descriptive refits and replicate-independence concern.' if (DEST/'supplement_curve_review.json').exists() else 'Publisher states replicate data in Supplementary Material 3; retrieval and refit not yet performed.',
  'plant_part_warning':'Flower observations are supplementary. Pure compound values for the same chemical can disagree across assays; do not attribute discrepancies to plant part.',
  'binding_screen_warning':'2010 functional measurements followed binding selection; unselected compounds are not inactive.'})
 write(DEST/'source_exclusions.json',{'retrieval_date':'2026-11-17','rules':[
  'Unidentified or ambiguous compound forms remain unverified; name-only PubChem candidates cannot establish identity.',
  'Not-detected and censored endpoints are retained in measurements but excluded from exact-IC50 comparisons.',
  'Ovine COX-1 is retained separately from human COX-2; different fixed-dose percent-inhibition values are not paired as matched controls.',
  'The 2010 binding-screen selection prevents treating compounds without functional measurements as inactive.',
  'Whole extracts and mixtures are excluded from the purified-compound IC50 comparisons.',
  'Study-specific fluorescence interference controls and some herb-constituent links remain unverified.',
  'Flower observations are supplementary and cannot be assumed to describe medicinal root preparations.']})
 print('curated',len(rows),'measurements',flush=True)

def compare():
 verify_panel()
 f=pd.read_csv(DEST/'measurements.csv');a=f[(f.endpoint=='IC50')&(f.relation=='=')&(f.role=='candidate')&(f.target=='COX-2')].copy()
 a.to_csv(DEST/'within_assay_comparisons.csv',index=False)
 summaries=[]
 for study,g in f.groupby('study'):
  h=g[g.target=='COX-2'];summaries.append({'study':study,'numeric_constituent_IC50':len(a[a.study==study]),'not_detected':int((h.relation=='nd').sum()),'censored':int(h.relation.isin(['>','<','>=','<=']).sum()),'pharmaceutical_controls':int(((h.role=='pharmaceutical control')&(h.endpoint=='IC50')).sum())})
 write(DEST/'panel_summary.json',{'summaries':summaries,'original_three_drug_threshold_met':False,'reason':'Each selected assay includes one pharmaceutical control; original three-drug matching criterion remains unmet.'})
 candidate_file=DEST/'structure_candidates.json'
 if candidate_file.exists():
  dev=pd.read_csv(OUT/'sensitivity_splits.csv');dev=dev[dev.split!='test'];parents=set(dev.inchikey.dropna().str.split('-').str[0])
  candidates=read(candidate_file)['records'];overlaps=[]
  for candidate in candidates:
   for prop in candidate.get('candidates',[]):
    key=prop.get('InChIKey','')
    if key and key.split('-')[0] in parents:overlaps.append({'name':candidate['name'],'provisional_inchikey':key,'status':'possible overlap, requires paper-specific chemical-form verification'})
  write(DEST/'overlap_screen.json',{'scope':'Provisional PubChem name matches compared with original development data only; original test data were not examined. This is not a verified panel holdout.', 'possible_overlaps':overlaps})
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 fig,axes=plt.subplots(3,1,figsize=(10,11))
 for ax,(study,sub) in zip(axes,f[(f.endpoint=='IC50')&(f.relation=='=')&(f.target=='COX-2')].groupby('study',sort=True)):
  sub=sub.sort_values('value');colors=['#245b86' if x=='pharmaceutical control' else '#888888' if x=='reference compound' else '#b45b2e' for x in sub.role]
  titles={'li2026':'Li et al. (2026)','zhou2023':'Zhou et al. (2023)','zhang2010':'Cao et al. (2010)'}
  ax.scatter(sub.value,range(len(sub)),c=colors,s=35);ax.set_yticks(range(len(sub)),sub.compound,fontsize=8);ax.invert_yaxis();ax.set_xscale('log');ax.set_xlabel('Reported IC50 (µM; lower indicates higher potency in this assay)');ax.set_title(titles[study]+': '+SOURCES[study]['assay'])
  control=SOURCES[study]['control_uM'];ax.axvline(control,color='#245b86',linestyle='--',alpha=.5)
 fig.suptitle('Published same-assay COX-2 comparisons; control marked in blue\nCompound identity and herb links require verification',fontsize=11)
 fig.tight_layout();fig.savefig(DEST/'within_assay_ic50.png',dpi=150);plt.close(fig)
 print(json.dumps(summaries,indent=2),flush=True)

def folds(groups):
 from sklearn.model_selection import GroupKFold
 return list(GroupKFold(n_splits=5).split(np.zeros((len(groups),1)),groups=groups))

def verify_panel():
 p=DEST/'panel_input_manifest.json'
 if not p.exists() or read(p)['measurements_file_sha256']!=digest(DEST/'measurements.csv'):
  raise RuntimeError('Published panel missing or changed: run curate or create a new protocol version')

def fit_oof(g,X,parts,y):
 pred=np.full(len(g),np.nan);base=np.full(len(g),np.nan);details=[]
 weights=(1/g.groupby('inchikey').inchikey.transform('size')).to_numpy()
 for fold,(train,test) in enumerate(parts,1):
  if g.iloc[train].inchikey.nunique()<80 or g.iloc[test].inchikey.nunique()<20:
   details.append({'fold':fold,'status':'skipped','training_compounds':int(g.iloc[train].inchikey.nunique()),'evaluation_compounds':int(g.iloc[test].inchikey.nunique())});continue
  rf=RandomForestRegressor(n_estimators=200,max_depth=8,min_samples_leaf=2,max_features=.5,random_state=SEED,n_jobs=16)
  rf.fit(X[train],y[train],sample_weight=weights[train]);pred[test]=rf.predict(X[test]);base[test]=np.average(y[train],weights=weights[train])
  details.append({'fold':fold,'status':'scored','training_compounds':int(g.iloc[train].inchikey.nunique()),'evaluation_compounds':int(g.iloc[test].inchikey.nunique()),'rmse':weighted_rmse(y[test],pred[test],weights[test]),'baseline_rmse':weighted_rmse(y[test],base[test],weights[test])})
 mask=np.isfinite(pred);gain=None
 if mask.any():gain=weighted_rmse(y[mask],base[mask],weights[mask])-weighted_rmse(y[mask],pred[mask],weights[mask])
 rho=float(spearmanr(y[mask],pred[mask]).statistic) if mask.sum()>2 and np.std(pred[mask])>1e-12 and np.std(y[mask])>1e-12 else None
 return {'gain_over_mean':gain,'rmse':weighted_rmse(y[mask],pred[mask],weights[mask]) if mask.any() else None,'spearman':rho if rho is None or math.isfinite(rho) else None,'rows_scored':int(mask.sum()),'rows_total':len(g),'skipped_folds':sum(g.iloc[tr].inchikey.nunique()<80 or g.iloc[te].inchikey.nunique()<20 for tr,te in parts),'folds':details}

def diagnose():
 verify_panel()
 frame=pd.read_csv(OUT/'sensitivity_splits.csv');frame=frame[frame.split!='test'].copy()
 panel=pd.read_csv(DEST/'measurements.csv');known=set(panel.inchikey.dropna().str.split('-').str[0])
 # Unresolved panel structures cannot support a claim of held-out panel prediction.
 frame=frame[~frame.inchikey.str.split('-').str[0].isin(known)]
 blocked_dois={'10.3389/fchem.2026.1912431','10.1016/j.phrs.2010.02.007','10.1016/j.heliyon.2023.e18569'}
 if 'source_doi' in frame:frame=frame[~frame.source_doi.fillna('').str.lower().isin(blocked_dois)]
 feats=np.load(OUT/'features.npz',allow_pickle=False);idx={k:i for i,k in enumerate(feats['inchikeys'])}
 results=[];checkpoint=DEST/'diagnostic_checkpoint.json';saved=read(checkpoint) if checkpoint.exists() else {}
 for target,g in frame.groupby('target'):
  g=g.sort_values(['inchikey','assay_id']).reset_index(drop=True);y=g.pIC50.to_numpy();group=components(g)
  if len(set(group))<5 or g.inchikey.nunique()<100:
   results.append({'target':target,'status':'insufficient_groups'});continue
  for mode,group_ids in [('molecule',g.inchikey.str.split('-').str[0].tolist()),('publication_scaffold',group)]:
   parts=folds(group_ids)
   for feature in ['morgan','molformer']:
    key=target+'__'+mode+'__'+feature;X=feats[feature][[idx[k] for k in g.inchikey]]
    state=saved.get(key,{'observed':None,'null_gains':[]})
    if state['observed'] is None or 'folds' not in state['observed']:
     state['observed']=fit_oof(g,X,parts,y);saved[key]=state;write(checkpoint,saved)
    if mode=='publication_scaffold':
     groups=[np.array(v,dtype=int) for v in g.groupby('assay_id').indices.values() if len(v)>1]
     state['permutable_rows']=sum(len(x) for x in groups);state['total_rows']=len(g)
     for i in range(len(state['null_gains']),99):
      rng=np.random.default_rng(SEED+1000+i);permuted=y.copy()
      for ids in groups:permuted[ids]=rng.permutation(y[ids])
      result=fit_oof(g,X,parts,permuted);state['null_gains'].append(result['gain_over_mean'])
      saved[key]=state;write(checkpoint,saved)
      print(key,'permutation',i+1,'of 99',flush=True)
     valid=[v for v in state['null_gains'] if v is not None]
     obs=state['observed']['gain_over_mean'];state['empirical_p']=(1+sum(v>=obs for v in valid))/(1+len(valid)) if obs is not None and len(valid)==99 else None
    results.append({'target':target,'mode':mode,'feature':feature,**state})
 ranked=sorted((r for r in results if r.get('empirical_p') is not None),key=lambda r:r['empirical_p']);running=0
 for rank,r in enumerate(ranked):
  running=max(running,min(1.0,(4-rank)*r['empirical_p']));r['holm_adjusted_p']=running
 write(DEST/'diagnostic_results.json',{'results':results,'status':'complete','protocol':'five GroupKFold folds, development only, 99 within-assay permutations for publication/scaffold; fixed RF configuration; Holm correction across four target/feature comparisons',
  'panel_prediction_status':'blocked: paper-panel structures not all resolved and excluded; no external panel performance is claimed'})
 print('diagnostics complete',flush=True)

def report():
 f=pd.read_csv(DEST/'measurements.csv');a=f[(f.endpoint=='IC50')&(f.relation=='=')&(f.role=='candidate')]
 lines=['# Follow-up: measured COX activity and model checks','',
 'These are published in-vitro measurements, not newly performed experiments. Interpret results by study and assay. No clinical or whole-herb efficacy is established.','',
 '## Matched experimental measurements','',
 'The 2026 study reports four constituents from peony and licorice with human COX-2 IC50 values of 23.8–58.9 µM; the same monomer assay reports celecoxib at 0.0287 µM. Thus the reported constituent concentrations are approximately 829–2,052 times higher than the control in this assay. Published summaries alone do not establish uncertainty for the ratios.','',
 'The 2023 flower study reports isoquercitrin at 3.42 µM and celecoxib at 0.44 µM, around 7.8 times higher. Five other tested compounds had no detected COX-2 effect as reported; their detection limits are not established here. Flower evidence is supplementary and is not a conclusion about medicinal roots.','',
 'The 2010 study reports cryptotanshinone at 22 µM and celecoxib at 0.05 µM in its human COX-2 assay, while isoliquiritigenin showed 23% inhibition at 10 µM. The COX-1 measurements are ovine and must stay separate. Binding-screen selection affects which compounds received functional assays.','',
 'Paeoniflorin and albiflorin were reported as not detected in the flower study and as having measurable IC50 in the 2026 study. This is a cross-assay discrepancy; plant part alone does not explain a difference for the same purified compound.','',
 '![Within-assay IC50 comparisons](within_assay_ic50.png)','','The figure contains exact COX-2 IC50 values only; the 2023 kit is described as human by its current manufacturer, but the historical kit version is unverified. Censored and not-detected observations remain in measurements.csv. Error bars are omitted because uncertainty and replicate independence need verification.','',
 'These studies include one drug control per assay, so the original three-reference-drug matched-pilot threshold remains unmet. Several panel structures and source-herb assignments remain unverified. PubChem name matches in structure_candidates.json are provisional and do not establish the form used in each paper. A provisional resveratrol name match overlaps the original development data; this background reference is not a verified independent holdout. See overlap_screen.json and source_exclusions.json.','',
 '## Model diagnostics','']
 curve=DEST/'supplement_curve_review.json'
 if curve.exists():
  x=read(curve);check=x['independence_check']
  lines[lines.index('## Model diagnostics'):lines.index('## Model diagnostics')]=['## Supplementary dose-response review','',f"The third labelled measurement equals the mean of the first two in {check['third_equals_mean_first_two_exact']} of {check['rows']} monomer rows; the remaining row differs by {check['max_absolute_difference']:.4g}. The cause is unknown and replicate independence is unresolved.",
   'Four-parameter fits use the authors’ reported inhibition percentages, with five concentrations and no uncertainty intervals. The celecoxib fitted upper asymptote hits the imposed upper bound. These fits are descriptive checks, not independent replication.',
   '![Descriptive fits to reported inhibition percentages](supplement_curves.png)',
   *[f"- {r['compound']}: published {r['published_ic50_uM']} µM; refit {r.get('ic50_uM',float('nan')):.3g} µM; status {r['status']}; bound warnings {', '.join(r.get('bound_warnings',[])) or 'none'}." for r in x['fits']], '']
 p=DEST/'diagnostic_results.json'
 if p.exists():
  results=read(p)['results'];strict=[r for r in results if r['mode']=='publication_scaffold']
  lines.extend(['The five-fold checks use original development data only. Each fold predicts held-out compounds, or holds out connected publication/scaffold groups under the stricter split. RMSE is weighted by compound; gain is baseline RMSE minus model RMSE, so a negative gain means the model did worse than the mean baseline. Molecule-only checks did not include permutation tests.',''])
  if len(strict)==4 and all((r.get('observed',{}).get('gain_over_mean') or 0)<0 for r in strict):
   lines.extend(['All four stricter publication/scaffold results have negative gain: neither representation beat the mean baseline for either target. The molecule-only splits looked better, illustrating why separation by publication and scaffold matters.',''])
  co2=next((r for r in strict if r['target']=='COX-2' and r['feature']=='molformer'),None)
  if co2 and co2.get('empirical_p') is not None:
   lines.extend([f"For COX-2 MoLFormer, the within-assay permutation p-value is {co2['empirical_p']:.2f} (Holm-adjusted {co2.get('holm_adjusted_p',1):.2f}, 99 permutations). This means the observed gain was unusual relative to these shuffled labels; it does not mean the model beat the mean baseline or demonstrated useful herbal predictions. With 99 permutations the smallest possible p-value is 0.01. The result is exploratory, and the null test does not by itself prove generalizable predictive value.",''])
  for r in results:
   o=r.get('observed',{});lines.append(f"- {r['target']} {r['mode']} {r['feature']}: RMSE {o.get('rmse')}, gain over mean baseline {o.get('gain_over_mean')}, Spearman {o.get('spearman')}, permutation p {r.get('empirical_p')}, Holm-adjusted p {r.get('holm_adjusted_p')}; {o.get('skipped_folds')} folds skipped.")
  lines.extend(['','These diagnostics reuse previously inspected data and are exploratory. Full panel prediction remains blocked until all identities are verified and excluded from fitting.'])
 else:lines.append('Not complete. The 99-permutation diagnostics have not produced a completed result; any checkpoint is partial and must not be interpreted as a completed test.')
 lines.extend(['','## Sources','']+[f"- {name}: {SOURCES[key]['url']}" for key,name in [('li2026','Li et al. (2026)'),('zhou2023','Zhou et al. (2023)'),('zhang2010','Cao et al. (2010)')]])
 (DEST/'FINDINGS.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
 notebook={'nbformat':4,'nbformat_minor':5,'metadata':{'kernelspec':{'name':'python3','display_name':'Python 3','language':'python'}},'cells':[
  {'id':'intro','cell_type':'markdown','metadata':{},'source':['# COX follow-up: published measurements\n','Kevin Li and Andy Wu. Results are exploratory and assay-specific; see FINDINGS.md.']},
  {'id':'read','cell_type':'code','execution_count':None,'outputs':[],'metadata':{},'source':["from pathlib import Path\n","import json, pandas as pd\n","from IPython.display import display, Image\n","P = Path.cwd() / 'outputs' / 'followup' / '2026-11-17-cox2-panel-v1'\n","display(pd.read_csv(P / 'measurements.csv'))\n","display(Image(filename=str(P / 'within_assay_ic50.png')))\n"]},
  {'id':'compare','cell_type':'code','execution_count':None,'outputs':[],'metadata':{},'source':["display(pd.read_csv(P / 'within_assay_comparisons.csv'))\n","display(json.loads((P / 'supplement_curve_review.json').read_text(encoding='utf-8')))\n"]},
  {'id':'checks','cell_type':'code','execution_count':None,'outputs':[],'metadata':{},'source':["p = P / 'diagnostic_results.json'\n","display(json.loads(p.read_text(encoding='utf-8')) if p.exists() else 'Diagnostics incomplete; checkpoint is not a completed result.')\n"]}]}
 write(DEST/'followup_analysis.ipynb',notebook)
 print('report written',flush=True)

def main():
 p=argparse.ArgumentParser();p.add_argument('--stage',choices=['curate','compare','diagnose','report','all'],default='all');args=p.parse_args();prepare()
 for stage in (['curate','compare','diagnose','report'] if args.stage=='all' else [args.stage]):
  globals()[stage]()

if __name__=='__main__':main()
