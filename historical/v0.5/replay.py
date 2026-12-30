"""Fetch only frozen, hash-checked QLP URLs. All writes stay in the extracted project."""
from sample import *
from pathlib import Path
import sys
def source(r):
    s=int(r['sector']);tic=int(r['tic'])
    url=link(s,tic)
    if r['url']!=url:raise ValueError(r['url'])
    return url
def checked(r,b):
    if hashlib.sha256(b).hexdigest()!=r['sha256']:raise ValueError('checksum '+r['tic'])
    return b
def fetch(r):return checked(r,get(source(r)))
def bundle(i,pool):
    rows=read(ING/f'batches/{i}.csv')
    dest=RAW/f'{i}.bin'
    if dest.exists():
        with dest.open('rb') as h:
            for r in rows:
                assert int(r['offset'])==h.tell()
                checked(r,h.read(int(r['length'])))
            assert not h.read(1)
        return
    tmp=dest.with_suffix('.partial')
    with tmp.open('wb') as h:
        for r,b in zip(rows,pool.map(fetch,rows),strict=True):
            assert h.tell()==int(r['offset']) and len(b)==int(r['length'])
            h.write(b)
    tmp.replace(dest)
def saved(job):
    d,r=job
    url=source(r)
    if r['filename'] not in (url.split('/')[-1],f"s{int(r['sector']):04}-{r['tic']}.fits"):raise ValueError('Bad path')
    d.mkdir(exist_ok=True,parents=True)
    f=d/r['filename']
    if f.exists():checked(r,f.read_bytes())
    else:
        tmp=f.with_suffix('.part')
        tmp.write_bytes(fetch(r));tmp.replace(f)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=10)
    ap.add_argument('--from-batch',type=int,default=100000)
    ap.add_argument('--until',type=int,default=1000000)
    ap.add_argument('--which',choices=['new','base','extra','all'],default='new')
    a=ap.parse_args()
    assert 100000<=a.from_batch<a.until<=1000000 and a.from_batch%1000==0 and a.until%1000==0
    RAW.mkdir(exist_ok=True)
    with ThreadPoolExecutor(a.jobs) as pool:
        if a.which in ('new','all'):
            for i in range(a.from_batch,a.until,1000):
                bundle(i,pool);print('new',i+1000,flush=True)
        if a.which in ('base','all'):
            x=read(BASE/'base/sample.csv')
            for j in range(0,len(x),1000):
                list(pool.map(saved,[(BASE/'base/tess100k/raw',r) for r in x[j:j+1000]]));print('base',j+1000,flush=True)
        if a.which in ('extra','all'):
            for folder in ('extra','base/tess10k/extra','base/tess100k/extra'):
                rr=read(BASE/folder/'manifest.csv')
                list(pool.map(saved,[(BASE/folder/'raw',r) for r in rr]));print(folder,len(rr),flush=True)
if __name__=='__main__':main()
