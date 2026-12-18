from pathlib import Path
import concurrent.futures
import urllib.request
import time
import hashlib
import zipfile
import json

ROOT=Path(__file__).resolve().parents[1]
DEST=ROOT/'data/raw/E-MTAB-6389'
DEST.mkdir(parents=True,exist_ok=True)
URL='https://ftp.ebi.ac.uk/pub/databases/microarray/data/experiment/MTAB/E-MTAB-6389/E-MTAB-6389.processed.1.zip'
SIZE=479897067
CHUNK=4*1024*1024
PARTS=DEST/'zip_chunks'
PARTS.mkdir(exist_ok=True)

def chunk(i):
    start=i*CHUNK;end=min(SIZE,start+CHUNK)-1
    p=PARTS/f'{i:04d}.part'
    if p.exists() and p.stat().st_size==end-start+1:return i
    for attempt in range(4):
        try:
            req=urllib.request.Request(URL,headers={'Range':f'bytes={start}-{end}'})
            with urllib.request.urlopen(req,timeout=90) as r:
                if r.status!=206 or not r.headers.get('Content-Range','').startswith(f'bytes {start}-{end}/'):
                    raise RuntimeError('Server did not honor exact range')
                data=r.read(CHUNK+1)
            if len(data)!=end-start+1:raise RuntimeError('Incomplete byte range')
            p.write_bytes(data)
            return i
        except Exception:
            if attempt==3:raise
            time.sleep(1+attempt)

target=DEST/'E-MTAB-6389.processed.1.zip'
if not target.exists() or target.stat().st_size!=SIZE:
    total=(SIZE+CHUNK-1)//CHUNK
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        futures=[pool.submit(chunk,i) for i in range(total)]
        for n,f in enumerate(concurrent.futures.as_completed(futures),1):
            f.result()
            if n%10==0:print('CHUNKS',n,'/',total,flush=True)
    build=DEST/'E-MTAB-6389.assembled.zip'
    h=hashlib.sha256()
    with build.open('wb') as out:
        for i in range(total):
            b=(PARTS/f'{i:04d}.part').read_bytes();out.write(b);h.update(b)
    assert build.stat().st_size==SIZE
    build.replace(target)
    (DEST/'range_manifest.json').write_text(json.dumps({'url':URL,'bytes':SIZE,'sha256':h.hexdigest(),'chunk_bytes':CHUNK,'n_chunks':total},indent=2))
with zipfile.ZipFile(target) as z:
    print('FILES',[(i.filename,i.file_size) for i in z.infolist()],flush=True)
    for i in z.infolist():
        if i.filename.endswith('data_exp_icc.txt'):
            final=(DEST/i.filename).resolve();assert final.is_relative_to(DEST.resolve())
            if not final.exists():z.extract(i,DEST)
print('COMPLETE',flush=True)
