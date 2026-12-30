"""Deterministic, pre-specified sampling. No reads of the photometry or mass-search results."""
from pathlib import Path
import csv,hashlib,shutil,json
R=Path(__file__).resolve().parent
B=R.parent
S='355307957-20261229'
def h(a):
    return hashlib.sha256(a).hexdigest()
def rank(tic,kind='sample'):
    return h(f'{S}|{kind}|{tic}'.encode('ascii'))
def read(path):
    with path.open(newline='') as f:return list(csv.DictReader(f))
def write(path,a):
    with path.open('w',newline='') as f:
        out=csv.DictWriter(f,list(a[0]));out.writeheader();out.writerows(a)
def freeze():
    if (R/'plan.json').exists():raise RuntimeError('Plan already fixed. Compare existing files instead.')
    shape=B/'target/results/shapes.json'
    shutil.copyfile(shape,R/'shapes.json')
    out=[];seen=set();batches=[]
    for start in range(100000,200000,1000):
        file=B/f'ingest/batches/{start}.csv'
        a=read(file)
        assert len(a)==1000 and all(r['split']=='million' for r in a)
        for r in a:
            assert r['tic'] not in seen;seen.add(r['tic'])
        batches.append(dict(start=start,sha256=h(file.read_bytes())))
        for r in sorted(a,key=lambda r:rank(r['tic']))[:10]:
            out.append(dict(start=start,phase=int(rank(r['tic'],'phase')[:13],16)/2**52,**r))
    assert len(out)==1000 and len(seen)==100000
    write(R/'manifest.csv',out);write(R/'batches.csv',batches)
    roots=['protocol.md','manifest.csv','shapes.json','batches.csv','select_stars.py']
    modules=['scan.py','scale.py','search.py','pilot_thresholds.json','periods.py','profiles.py','sample.py']
    files={k:h((R/k).read_bytes()) for k in roots}
    files.update({'../'+k:h((B/k).read_bytes()) for k in modules})
    (R/'plan.json').write_text(json.dumps(dict(seed=S,files=files),indent=2)+'\n')
    print(h((R/'plan.json').read_bytes()))
if __name__=='__main__':freeze()
