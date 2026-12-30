"""Visual diagnostics of the independent, phase-blind search in the second sector."""
from profiles import *
from concurrent.futures import ThreadPoolExecutor
def one(entry):
    main,cov,a,b=entry
    if not b:return
    f=HERE/'extra/raw'/a['filename']
    blob=f.read_bytes();assert hashlib.sha256(blob).hexdigest()==a['sha256']
    with fits.open(BytesIO(blob),memmap=False) as ff:
        z=ff[1].data
        values=profile(z['TIME'].astype(float),z[b['flux']].astype(float),float(b['blind_period']),float(b['blind_epoch_btjd']),z['QUALITY'])
        return main['tic'],encode(values)
def main():
    root=HERE/'second';root.mkdir(exist_ok=True)
    total=0
    with ThreadPoolExecutor(2) as pool:
        for i in range(100000,1000000,1000):
            p=HERE/f'extra/chunks/{i}.json'
            while not p.exists():time.sleep(3)
            out=root/p.name
            if not out.exists():
                curves=dict(x for x in pool.map(one,json.loads(p.read_text())) if x)
                out.with_suffix('.tmp').write_text(json.dumps(curves))
                out.with_suffix('.tmp').replace(out)
            total+=len(json.loads(out.read_text()))
            if i%10000==9000:print(i+1000,total,flush=True)
if __name__=='__main__':main()
