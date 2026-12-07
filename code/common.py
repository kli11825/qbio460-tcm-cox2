from pathlib import Path
import hashlib,json
ROOT=Path(__file__).resolve().parent
AUDIT=ROOT/'data'/'audit_snapshot'
if not AUDIT.exists():AUDIT=ROOT.parent/'qbio460_data_audit'
CACHE=ROOT/'data'/'cache'
OUT=ROOT/'outputs'
MODEL=ROOT/'models'/'molformer'
TARGETS={'COX-1':'CHEMBL221','COX-2':'CHEMBL230'}
MODEL_ID='ibm-research/MoLFormer-XL-both-10pct'
REVISION='7b12d946c181a37f6012b9dc3b002275de070314'
SEED=460
for p in (CACHE,OUT):p.mkdir(parents=True,exist_ok=True)
def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def write(p,x):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
