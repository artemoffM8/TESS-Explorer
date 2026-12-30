"""Resume VizieR on a working mirror. Never assume a partial response is a negative match."""
from verify import *
import traceback
mirrors=['https://vizier.idia.ac.za/viz-bin/asu-tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv','https://vizier.idia.ac.za/viz-bin/asu-tsv']
def unit(task):
    start,grp=task
    f=CACHE/f'batch{start:04d}.tsv.gz'
    loc=f.with_suffix('.url')
    if f.exists():
        try:
            rows,item=parse(grp,f)
            if loc.exists():item['url']=loc.read_text().strip()
            return rows,item
        except Exception as e:
            print(start,'invalid',str(e)[:86],flush=True);f.replace(f.with_suffix('.bad'))
    for i in range(18):
        url=url_for(grp).replace(MIRROR,mirrors[i%3])
        tmp=f.with_suffix('.part')
        try:
            b=subprocess.check_output(['curl','-fsSL','--connect-timeout','20','--max-time','200',url])
            tmp.write_bytes(gzip.compress(b,mtime=0))
            rows,item=parse(grp,tmp)
            loc.write_text(url);tmp.replace(f)
            item.update(file=f.name,url=url)
            print('Done',start,len(rows),i%3,flush=True)
            time.sleep(2)
            return rows,item
        except Exception as e:
            print('problem',start,i%3,len(grp),str(e)[:90],flush=True)
            if tmp.exists():
                txt=gzip.decompress(tmp.read_bytes()).decode('utf-8',errors='replace')
                print([q[:98] for q in txt.splitlines() if 'Error=' in q or 'Warning=' in q][:1],flush=True)
            time.sleep(min(240,5*2**i))
    raise RuntimeError(start)
def main():
    CACHE.mkdir(exist_ok=True)
    master=[];jobs=[];sent=0
    with ThreadPoolExecutor(3) as pool:
        for i in range(100000,1000000,1000):
            c=BASE.parent/f'chunks/{i}.csv'
            while not c.is_file():time.sleep(6)
            a=table(BASE.parent/f'ingest/batches/{i}.csv')
            for m,r in zip(a,table(c),strict=True):
                assert m['tic']==r['tic']
                if r['strong']=='1':master.append(m)
            while sent+SIZE<=len(master) or (i==999000 and sent<len(master)):
                group=master[sent:sent+SIZE];jobs.append(pool.submit(unit,(sent,group)));sent+=len(group)
                if '--test' in sys.argv and sent>=7480:break
            if '--test' in sys.argv and sent>=7480:break
        matched=[];meta=[]
        for job in jobs:
            hits,item=job.result()
            matched.extend(hits);meta.append(item)
    if '--test' in sys.argv:return
    (BASE/'strong.txt').write_text('\n'.join(r['tic'] for r in master)+'\n')
    (BASE/'requests.json').write_text(json.dumps(meta,indent=2))
    write(BASE/'strong.csv',FIELDS,matched)
    print('complete',len(master),len(matched))
if __name__=='__main__':main()
