"""Download only the pinned MoLFormer inference files; verify published hashes."""
import hashlib,requests
from common import *

def main():
    MODEL.mkdir(parents=True,exist_ok=True)
    previous=read(MODEL/'download_manifest.json').get('revision') if (MODEL/'download_manifest.json').exists() else None
    d=requests.get(f'https://huggingface.co/api/models/{MODEL_ID}/revision/{REVISION}',params={'blobs':'true'},timeout=30)
    d.raise_for_status();meta=d.json();entries=[]
    allowed={'model.safetensors','config.json','tokenizer.json','tokenizer_config.json','special_tokens_map.json','README.md','LICENSE'}
    for item in meta['siblings']:
        name=item['rfilename']
        if name not in allowed and not name.endswith('.py'):continue
        if '/' in name:continue
        path=MODEL/name;expected=(item.get('lfs') or {}).get('sha256')
        if not path.exists() or expected and digest(path)!=expected or not expected and previous!=REVISION:
            url=f'https://huggingface.co/{MODEL_ID}/resolve/{REVISION}/{name}'
            for attempt in (1,2):
                try:
                    with requests.get(url,stream=True,timeout=(15,60)) as r:
                        r.raise_for_status();size=0
                        with path.with_suffix(path.suffix+'.part').open('wb') as f:
                            for chunk in r.iter_content(1024*1024):
                                size+=len(chunk)
                                if size>230_000_000:raise ValueError('Model file exceeds expected bound')
                                f.write(chunk)
                    path.with_suffix(path.suffix+'.part').replace(path);break
                except (requests.ConnectionError,requests.Timeout):
                    if attempt==2:raise
        sha=digest(path)
        if expected and sha!=expected:raise ValueError('Weight checksum mismatch')
        entries.append({'name':name,'bytes':path.stat().st_size,'sha256':sha,'expected_lfs_sha256':expected})
        print('verified',name,path.stat().st_size,flush=True)
    write(MODEL/'download_manifest.json',{'model_id':MODEL_ID,'revision':REVISION,'files':entries})
if __name__=='__main__':main()
