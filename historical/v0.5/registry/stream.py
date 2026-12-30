"""Queue remote matches for the initial sample and all additional primary alerts."""
from verify import *
from concurrent.futures import ThreadPoolExecutor
def check(task):
    start,grp=task
    f=CACHE/f'batch{start:04d}.tsv.gz'
    for i in range(3):
        try:
            if not f.exists():query(task)
            hits,p=parse(grp,f)
            write(CACHE/f'batch{start:04d}.csv',FIELDS,hits)
            print('Done',start,len(hits),flush=True)
            return
        except Exception as e:
            print(start,repr(e)[:240],flush=True)
            if f.exists():f.replace(f.with_suffix('.bad'))
            time.sleep(2**i)
    raise RuntimeError(start)
def stream():
    first=(BASE/'first.txt').read_text().splitlines()
    queue=list(first);seen=1000;sent=1000
    futures=[]
    with ThreadPoolExecutor(4) as pool:
        while seen<10000:
            p=BASE.parent/'sample.csv'
            stars=table(p if p.exists() else BASE.parent/'ingest/partial.csv')
            while seen+10<=len(stars):
                file=BASE.parent/'cache'/f'group-{seen:05}.json'
                if not file.exists():break
                data=json.loads(file.read_text())
                for i,z in enumerate(data):
                    assert z['tic']==stars[seen+i]['tic']
                    if any(z.get(n,{}).get('stable') for n in ('fast','wide')) or z.get('det',{}).get('passed') or (z.get('sap',{}).get('passed') and z['sap']['score']>=8 and z['sap']['n_repeated']>=3):
                        queue.append(z['tic'])
                seen+=10
            lookup={z['tic']:z for z in stars}
            (BASE/'order.txt').write_text('\n'.join(queue)+'\n')
            while sent+SIZE<=len(queue) or (seen==10000 and sent<len(queue)):
                task=(sent,[lookup[t] for t in queue[sent:sent+SIZE]])
                futures.append(pool.submit(check,task));sent+=SIZE
            if seen<10000:time.sleep(5)
        for f in futures:f.result()
    print('Finished',len(queue))
if __name__=='__main__':stream()

