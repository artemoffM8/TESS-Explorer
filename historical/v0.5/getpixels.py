"""TESScut downloader for a ranked queue. Do at most 3 simultaneous requests."""
from search import HERE,readcsv
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse,subprocess,hashlib,time,zipfile
from astropy.io import fits
from io import BytesIO
D=HERE/'pixels'/'data'
def url(r):
    return 'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={dec}&y=9&x=9&units=px&sector={sector}'.format(**r)
def path(r):
    return D/"{sector}-{tic}.zip".format(**r)
def validate(f,row):
    with zipfile.ZipFile(f) as z:
        with fits.open(BytesIO(z.read(next(n for n in z.namelist() if n.endswith('fits'))))) as h:
            assert int(h[0].header['SECTOR'])==int(row['sector'])
            assert h[1].data['FLUX'].shape[1:]==(9,9)
def get(r):
    f=path(r)
    if f.exists():return True
    D.mkdir(parents=True,exist_ok=True)
    tmp=f.with_suffix('.tmp')
    for i in range(3):
        try:
            subprocess.run(['curl','-fsSL','--max-time','150',url(r),'-o',str(tmp)],check=True)
            validate(tmp,r)
            tmp.replace(f)
            print('ok',f.name,f.stat().st_size,flush=True)
            return True
        except Exception as e:
            print('retry',i,f.name,str(e)[:150],flush=True)
            time.sleep(3*(2**i))
    return False
def fetch(rows):
    with ThreadPoolExecutor(3) as pool:
        status=list(pool.map(get,{path(r):r for r in rows}.values()))
    print('cuts',len(status),'downloaded or cached',sum(status))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--queue',default='pixels/queue.csv')
    p.add_argument('--stable',action='store_true')
    a=p.parse_args()
    if a.stable:
        s=HERE/'sample.csv'
        x={r['tic']:r for r in readcsv(s if s.exists() else HERE/'ingest/partial.csv')}
        rows=[x[r['tic']] for r in readcsv(HERE/'variable/candidates.csv') if r['stable']=='1']
    else:
        rows=readcsv(HERE/a.queue)
    fetch(rows)
