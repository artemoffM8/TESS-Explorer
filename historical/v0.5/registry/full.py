"""13 public tables crossmatched against all targets within 120 arcsec or by exact TIC."""
from local import *
import local as lib
url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/691/A242/obaf-eb1&-out=TIC,RAJ2000,DEJ2000,PerSPOCy1,PerSPOCy2,PerSPOCy3,PerSPOCy4,PerQLPy1,PerQLPy2,PerQLPy3,PerQLPy4,score&-out.max=unlimited'
def ij(path):
    for line in path.read_text().splitlines():
        if not re.match(r'^ *[0-9]',line):continue
        tic,ra,dec,*other=[s.strip() for s in line.split('\t')]
        per=next((v for v in other[:-1] if v and float(v)>0),'')
        yield tic,ra,dec,per,'EB','score '+other[-1],'TIC '+tic,'https://vizier.cfa.harvard.edu/viz-bin/VizieR-5?-source=J/A%2BA/691/A242/obaf-eb1&TIC='+tic,''
def all_sources():
    yield from sources()
    dest=BASE/'obaf.tsv'
    yield 'IJspeert-2024',dest,'3ec363082c9893d7ec15e9feda2b99ab73866e6dedb18da54c06306e6db03eb6',69057,url,ij(dest)
lib.sources=all_sources
def sample(k):
    if not k:return table(ROOT/'base/sample.csv')
    for i in range(k,k+100000,1000):
        dest=ROOT/f'ingest/batches/{i}.csv'
        while not dest.is_file():time.sleep(7)
    return [t for i in range(k,k+100000,1000) for t in table(ROOT/f'ingest/batches/{i}.csv')]
if __name__=='__main__':
    dest=BASE/'results';dest.mkdir(exist_ok=True)
    stats=[]
    for k in range(0,1000000,100000):
        done=dest/f'{k}.json'
        if not done.exists():
            chunk=sample(k)
            assert len(chunk)==100000
            rows,counts=local(chunk)
            write(dest/f'{k}.csv',FIELDS,rows)
            done.write_text(json.dumps(counts,indent=2))
        stats.append(json.loads(done.read_text()))
        print('finished',k,flush=True)
    total=stats[0]
    for i,a in enumerate(total):
        for key in ('matched_rows','matched_targets','exact_targets','close_targets'):
            a[key]=sum(x[i][key] for x in stats)
    write(BASE/'catalogs.csv',list(total[0]),total)
    print(sum(z['source_rows'] for z in total),sum(z['matched_rows'] for z in total),flush=True)
