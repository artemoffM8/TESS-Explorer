"""Five VizieR cross-checks for each new strong dip, against public sky coordinates only."""
from stream import check
from verify import *
def main():
    CACHE.mkdir(exist_ok=True)
    master=table(BASE.parent/'sample.csv') if (BASE.parent/'sample.csv').is_file() else None
    allrows=[];jobs=[];sent=0
    with ThreadPoolExecutor(2) as pool:
        for i in range(100000,1000000,1000):
            c=BASE.parent/f'chunks/{i:06}.csv'
            while not c.is_file():time.sleep(2)
            b=master[i:i+1000] if master else table(BASE.parent/f'ingest/batches/{i:06}.csv')
            for m,r in zip(b,table(c),strict=True):
                assert m['tic']==r['tic']
                if r['strong']=='1':allrows.append(m)
            while sent+SIZE<=len(allrows) or (i==999000 and sent<len(allrows)):
                group=allrows[sent:sent+SIZE];jobs.append(pool.submit(check,(sent,group)));sent+=len(group)
        for job in jobs:job.result()
    (BASE/'strong.txt').write_text('\n'.join(r['tic'] for r in allrows)+'\n')
    matched=[];meta=[]
    for i in range(0,len(allrows),SIZE):
        hits,item=parse(allrows[i:i+SIZE],CACHE/f'batch{i:04d}.tsv.gz')
        matched+=hits;meta.append(item)
    write(BASE/'strong.csv',FIELDS,matched)
    (BASE/'requests.json').write_text(json.dumps(meta,indent=2))
    print(len(allrows),len(matched))
if __name__=='__main__':main()
