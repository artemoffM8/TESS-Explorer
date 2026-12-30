"""Crossmatch new strict repeats (only) to the nearest Gaia DR4 source within 4 arcsec."""
from search import *
import subprocess,json,io,sys
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlencode
R=HERE/'gaia'
def query(adql):
    u='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=adql))
    f=R/(hashlib.sha256(u.encode()).hexdigest()[:16]+'.csv')
    for i in range(4):
        if not f.exists():
            p=subprocess.run(['curl','-fsSL','--connect-timeout','10','--max-time','90',u+('' if i==0 else '&MAXREC='+str(2000+i*100))],capture_output=True)
            if p.returncode==0 and b'source_id' in p.stdout[:120]:
                f.write_bytes(p.stdout);f.with_suffix('.txt').write_text(u)
            else:
                print('retry',f.name,p.returncode,p.stdout[:120],flush=True);time.sleep(2**i+1);continue
        z=readcsv(f);assert len(z)<1000
        return z
    if " OR " in adql:
        prefix,conds=adql.split(" WHERE ",1)
        bits=conds.split(" OR ")
        return query(prefix+" WHERE "+" OR ".join(bits[:len(bits)//2]))+query(prefix+" WHERE "+" OR ".join(bits[len(bits)//2:]))
    if " IN (" in adql and ',' in adql.split(" IN (")[-1]:
        prefix,cond=adql.split(" IN (",1);bits=cond[:-1].split(',')
        return query(prefix+" IN ("+','.join(bits[:len(bits)//2])+')')+query(prefix+" IN ("+','.join(bits[len(bits)//2:])+')')
    raise RuntimeError(f.name)
def group(stars):
    cond=' OR '.join("1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',%.8f,%.8f,0.00111112))"%(float(t['ra']),float(t['dec'])) for t in stars)
    sky=query('SELECT TOP 1000 g.source_id,g.ra,g.dec,g.phot_g_mean_mag FROM gaiadr4.gaia_source AS g WHERE '+cond)
    out=[]
    for a in stars:
        x,y=float(a['ra']),float(a['dec'])
        options=[(3600*np.hypot((float(k['ra'])-x)*np.cos(np.deg2rad(y)),float(k['dec'])-y),k) for k in sky]
        d,k=min(options,key=lambda t:t[0]) if options else (100,{})
        if d<=4:
            out.append(dict(tic=a['tic'],distance_as=round(d,4),**k))
    return out
def fetch(job):
    tab,fields,ids=job
    return tab,query('SELECT TOP 1000 source_id,'+fields+' FROM gaiadr4.'+tab+' WHERE source_id IN ('+','.join(ids)+')')
tables={'vari_classifier_result':'classifier_best_class_name,classifier_best_class_prob','vari_eclipsing_binary':'frequency,frequency_error','nss_two_body_orbit':'solution_type,period,period_error','vari_rotation_modulation':'best_rotation_period'}
def process(job):
    ix,stars=job
    path=R/f'rows/{ix}.csv'
    if path.exists():
        saved=readcsv(path)
        assert [x['tic'] for x in saved]==[t['tic'] for t in stars]
        return saved
    from collections import defaultdict
    sky={a['tic']:a for i in range(0,len(stars),14) for a in group(stars[i:i+14])}
    ids=sorted(set(r['source_id'] for r in sky.values()))
    data=defaultdict(lambda:defaultdict(list))
    for k,fields in tables.items():
        if ids:
            tab,vals=fetch((k,fields,ids))
            for z in vals:
                assert z['source_id'] in ids
                data[tab][z['source_id']].append(z)
    rows=[]
    for t in stars:
        r={k:sky.get(t['tic'],{}).get(k,'') for k in ('tic','distance_as','source_id','ra','dec','phot_g_mean_mag')}
        r['tic']=t['tic']
        for k,fields in tables.items():
            solutions=data[k][r['source_id']]
            r[k+'_checked']=int(bool(r['source_id']))
            # retain all solutions in cached query results, prioritize orbital over EB
            if k=='nss_two_body_orbit':
                r['solutions']='|'.join(y['solution_type'] for y in solutions)
                solutions.sort(key=lambda y:(y['solution_type']=='EclipsingBinary','Orbital' not in y['solution_type']))
            for col in fields.split(','):r[col]=solutions[0][col] if solutions else ''
        r['eb_period']=1/float(r['frequency']) if r['frequency'] and float(r['frequency'])>0 else ''
        rows.append(r)
    writecsv(path.with_suffix('.tmp'),rows);path.with_suffix('.tmp').replace(path)
    print(ix,len(rows),len(sky),[z['tic'] for z in rows if 'Orbital' in z['solutions']],flush=True)
    return rows
def selection():
    yield from readcsv(HERE/'base/repeats.csv')
    for i in range(100000,1000000,1000):
        c=HERE/f'extra/chunks/{i}.json'
        while not c.is_file():time.sleep(4)
        for a,b,d,z in json.loads(c.read_text()):
            if z.get('strict_phase')==1 and z.get('blind_passed')==1:yield a
def main():
    (R/'rows').mkdir(exist_ok=True,parents=True)
    jobs=[];buffer=[];i=0
    with ThreadPoolExecutor(2) as pool:
        for a in selection():
            buffer.append(a)
            if len(buffer)==56:
                jobs.append(pool.submit(process,(i,buffer)));i+=len(buffer);buffer=[]
        if buffer:jobs.append(pool.submit(process,(i,buffer)))
        stars=[a for f in jobs for a in f.result()]
        writecsv(R/'verified.csv',stars)
        print(len(stars),sum(bool(r['eb_period']) for r in stars))
if __name__=='__main__':main()
