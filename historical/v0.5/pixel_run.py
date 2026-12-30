from registered import *
from getpixels import get,ThreadPoolExecutor
import traceback
def one(r):
    dest=P/'maps'/(key(r)+'.json')
    try:
        if not dest.exists():
            if not get(r):raise OSError('TESScut unavailable')
            analyze(r)
        z=json.loads(dest.read_text())['result']
        print('map',r['tic'],z['status'],flush=True)
        return z
    except Exception as e:
        print('ERROR',r['tic'],str(e),flush=True);traceback.print_exc()
        return dict(tic=r['tic'],reason=str(e)[:120])
import time
def selection(end=1000000):
    for i in range(100000,end,1000):
        x=HERE/f'extra/chunks/{i}.json'
        while not x.exists():time.sleep(3)
        master={r['tic']:r for r in readcsv(HERE/f'ingest/batches/{i}.csv')}
        for r,_,_,z in json.loads(x.read_text()):
            if z.get('strict_phase')==1 and z.get('blind_passed')==1:
                a=master[r['tic']]
                yield dict(tic=r['tic'],sector=r['sector'],ra=a['ra'],dec=a['dec'],qlp=f'raw/{i}.bin',offset=a['offset'],length=a['length'],sha256=a['sha256'],mode='box',reason='strict',period=r['period'],epoch=r['epoch_btjd'],duration_h=r['duration_h'])
def main():
    (P/'maps').mkdir(exist_ok=True,parents=True)
    queue=[];jobs=[]
    with ThreadPoolExecutor(3) as pool:
        for r in selection():
            queue.append(r);jobs.append(pool.submit(one,r))
            if len(jobs)%100==0:
                print('progress',len(jobs),sum(x.done() for x in jobs),flush=True)
                writecsv(P/'queue.partial.csv',queue)
        writecsv(P/'queue.csv',queue)
        res=[x.result() for x in jobs]
    good=[z for z in res if 'status'in z];bad=[z for z in res if 'status'not in z]
    writecsv(P/'locations.csv',good)
    if bad:writecsv(P/'issues.csv',bad)
    print(len(res),len(good),len(bad))
if __name__=='__main__':main()
