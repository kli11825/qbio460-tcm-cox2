"""Reproducible RDKit Morgan fingerprints and pinned frozen MoLFormer features."""
import os
os.environ['HF_MODULES_CACHE']=str(__import__('pathlib').Path(__file__).resolve().parent/'.hf_modules')
os.environ['HF_HUB_OFFLINE']='1'
os.environ['TRANSFORMERS_OFFLINE']='1'
import numpy as np
import pandas as pd
from rdkit import Chem,DataStructs
from rdkit.Chem import rdFingerprintGenerator
from common import *

def main(fingerprint_only=False):
    seeds=read(OUT/'seed_compounds.json');rows=pd.read_csv(OUT/'benchmark_splits.csv').to_dict('records')
    if (OUT/'sensitivity_splits.csv').exists():rows+=pd.read_csv(OUT/'sensitivity_splits.csv').to_dict('records')
    unique={x['inchikey']:x['smiles'] for x in seeds+rows};keys=sorted(unique);smiles=[unique[k] for k in keys]
    gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
    fp=np.stack([np.asarray(gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)),dtype=np.uint8) for s in smiles])
    result={'inchikeys':np.array(keys),'smiles':np.array(smiles),'morgan':fp}
    metadata={'inchikey_order':keys,'morgan':{'radius':2,'bits':2048,'include_chirality':True},'molformer':{'status':'not_requested'}}
    if not fingerprint_only:
        import torch
        from transformers import AutoModel,AutoTokenizer
        torch.set_num_threads(4);torch.manual_seed(SEED);np.random.seed(SEED)
        tokenizer=AutoTokenizer.from_pretrained(MODEL,local_files_only=True,trust_remote_code=True)
        model=AutoModel.from_pretrained(MODEL,local_files_only=True,trust_remote_code=True,deterministic_eval=True,use_safetensors=True)
        model.eval();device='cuda' if torch.cuda.is_available() else 'cpu';model.to(device)
        maxlen=int(model.config.max_position_embeddings)
        # Match the pretrained model's documented achiral canonical SMILES preparation.
        model_smiles=[Chem.MolToSmiles(Chem.MolFromSmiles(s),isomericSmiles=False) for s in smiles]
        signature=__import__('hashlib').sha256(json.dumps([keys,model_smiles,REVISION,SEED]).encode()).hexdigest()
        tokenized=tokenizer(model_smiles,add_special_tokens=True,truncation=False)
        lengths=[len(t) for t in tokenized['input_ids']]
        invalid=[i for i,n in enumerate(lengths) if n>maxlen or tokenizer.unk_token_id in tokenized['input_ids'][i]]
        if invalid:raise ValueError('Overlength/unknown-token SMILES require explicit policy; no silent truncation: '+str([(keys[i],lengths[i]) for i in invalid]))
        checkpoint=OUT/'embedding_checkpoint.npz';emb=np.full((len(keys),model.config.hidden_size),np.nan,dtype=np.float32)
        if checkpoint.exists():
            saved=np.load(checkpoint,allow_pickle=False)
            if np.array_equal(saved['keys'],np.array(keys)) and 'signature' in saved and str(saved['signature'])==signature:emb[:]=saved['embeddings']
        with torch.inference_mode():
            for start in range(0,len(keys),16):
                if np.isfinite(emb[start:start+16]).all():continue
                batch=tokenizer(model_smiles[start:start+16],padding=True,return_tensors='pt',truncation=False).to(device)
                output=model(**batch);emb[start:start+16]=output.pooler_output.cpu().numpy()
                np.savez_compressed(checkpoint,keys=np.array(keys),embeddings=emb,signature=signature)
                print('MoLFormer',min(start+16,len(keys)),'/',len(keys),device,flush=True)
        result['molformer']=emb
        metadata['molformer']={'status':'computed','model_id':MODEL_ID,'revision':REVISION,'pooling':'official pooler_output','deterministic_eval':True,
                               'seed':SEED,'device':device,'max_tokens':maxlen,'truncation':False,'frozen':True,'input_smiles':'RDKit canonical non-isomeric, matching pretraining','checkpoint_signature':signature}
    np.savez_compressed(OUT/'features.npz',**result);write(OUT/'feature_metadata.json',metadata)
    print('Feature rows',len(keys),flush=True)

if __name__=='__main__':
    import sys
    main('--fingerprint-only' in sys.argv)
