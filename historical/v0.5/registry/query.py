"""Public VizieR cone searches, 120 arcsec per position. Only public coordinates are submitted."""
from pathlib import Path
import csv,gzip,hashlib,json,re,subprocess,sys,time
from concurrent.futures import ThreadPoolExecutor

BASE=Path(__file__).resolve().parent
SOURCES=("B/vsx/vsx","I/358/vclassre","II/366/catv2021","J/MNRAS/519/5271/table","I/358/veb")
MIRROR="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
CACHE=BASE/"vizier"
SIZE=40

def table(path):
    with path.open(encoding="utf-8-sig") as src:
        return list(csv.DictReader(src))

def make_order():
    targets={r['tic']:r for r in table(BASE.parent/'sample.csv')}
    ids=(BASE/'order.txt').read_text().splitlines()
    assert len(set(ids))==len(ids)
    return [targets[i] for i in ids]

def url_for(group):
    pos="%0A".join(f"{float(t['ra']):.8f}{float(t['dec']):+.8f}".replace("+","%2B") for t in group)
    return f"{MIRROR}?-source={','.join(SOURCES)}&-c.rs=120&-out.add=_r,_q&-out.max=unlimited&-c=<<%0A{pos}%0A%3D%3D%3D%3D"

def query(task):
    start,group=task
    url=url_for(group)
    path=CACHE/f"batch{start:04d}.tsv.gz"
    if not path.exists():
        time.sleep(0.25)
        b=subprocess.check_output(["curl","-fsSL","--connect-timeout","15","--max-time","220","--retry","2",url])
        path.write_bytes(gzip.compress(b,mtime=0))
    text=gzip.decompress(path.read_bytes()).decode('utf-8',errors='replace')
    info=[line for line in text.splitlines() if 'Error=' in line or 'Warning=' in line]
    print(start,len(group),len(text),text.count('#INFO\t-c='),text.count('#INFO\tCatalogsExamined='),info[:2],flush=True)

if __name__=="__main__":
    CACHE.mkdir(exist_ok=True)
    order=make_order()
    tasks=[(start,order[start:start+SIZE]) for start in range(0,len(order),SIZE)]
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(query,tasks[:1] if "--first" in sys.argv else tasks))
