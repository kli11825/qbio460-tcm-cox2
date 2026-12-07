"""Read the published xlsx with bundled openpyxl; write a JSON intermediate only."""
import json,hashlib
from pathlib import Path
from openpyxl import load_workbook
P=Path(__file__).resolve().parent/'outputs'/'followup'/'2026-11-17-cox2-panel-v1'
p=P/'DataSheet3.xlsx';w=load_workbook(p,read_only=True,data_only=True)
s=w['monomeric compound'];groups=[]
for c in [1,8,15,22]:
 name=s.cell(4,c).value;obs=[]
 for r in range(4,9):
  obs.append({'concentration_uM':s.cell(r,c+1).value,'values':[s.cell(r,c+i).value for i in (2,3,4)],'reported_inhibition_percent':s.cell(r,c+5).value})
 groups.append({'compound':name,'rows':obs})
t=w['celecoxib-cayman'];control=[]
for row in t.iter_rows(min_row=4,values_only=True):
 if isinstance(row[1],(int,float)):control.append({'concentration_uM':row[1]/1000,'values':list(row[2:5]),'reported_inhibition_percent':row[6]})
z={'source':'DataSheet3.xlsx','sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'groups':groups,'control':control,
   'replicate_note':'Columns are labelled 1, 2, 3; independence requires verification. Reported inhibition columns are used for descriptive fitting.'}
(P/'supplement_monomer_raw.json').write_text(json.dumps(z,indent=2),encoding='utf-8')
print('Extracted',len(groups),'groups,',len(control),'control concentrations')
