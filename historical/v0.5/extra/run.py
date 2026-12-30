from check import *
import json,time,traceback
from scale import cut
s.RAW=f.RAW
def process(row):
    try:
        extra,cov=f.query(row)
        single=extra[0] if extra else {}
        chk=analyze_one((single,row)) if extra else {}
        return row,cov,single,chk
    except Exception as e:
        print("failed",row['tic'],str(e),flush=True);traceback.print_exc()
        return row,dict(tic=row['tic'],main_sector=row['sector'],sectors_checked='',n_found=0,n_possible='',low_coverage='',status='error'),{},{}
def run():
    master=None
    for d in (BASE/'chunks',BASE/'raw',BASE/'miss'):d.mkdir(exist_ok=True)
    total=hits=passed=0
    with ThreadPoolExecutor(8) as pool:
        for i in range(100000,1000000,1000):
            c=f.BASE/f'chunks/{i:06}.csv'
            dest=BASE/f'chunks/{i:06}.json'
            while not c.is_file():time.sleep(2)
            if not dest.is_file():
                batch=master[i:i+1000] if master else f.src.read(f.BASE/f'ingest/batches/{i:06}.csv')
                todo=[]
                for b,r in zip(batch,f.src.read(c),strict=True):
                    assert b['tic']==r['tic']
                    if r['strong']=='1':
                        todo.append(dict(r,ra=b['ra'],dec=b['dec'],split='million',origin='KSPSAP',method='clean',threshold=cut,sap_passed=r['sap_pass']))
                entries=list(pool.map(process,todo))
                dest.with_suffix('.tmp').write_text(json.dumps(entries,allow_nan=False))
                dest.with_suffix('.tmp').replace(dest)
            entries=json.loads(dest.read_text())
            total+=len(entries);hits+=sum(bool(z[-1]) for z in entries)
            passed+=sum(z[-1].get('strict_phase')==1 and z[-1].get('blind_passed')==1 for z in entries)
            print(i+1000,total,hits,passed,flush=True)
    out=[z for p in sorted((BASE/'chunks').glob('*.json')) for z in json.loads(p.read_text())]
    for k,file in enumerate(['origins','coverage','manifest','check']):
        f.write(BASE/(file+'.csv'),[z[k] for z in out if z[k]])
if __name__=='__main__':run()
