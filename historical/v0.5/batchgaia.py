"""Anonymous, asynchronous ADQL queries for strict multi-sector repeats."""
from orquery import *
from collections import defaultdict
import itertools,shutil
D=HERE/'async'
def getquery(label,adql):
    d=D/label;d.mkdir(exist_ok=True,parents=True)
    file=d/'result.csv'
    q=d/'input.txt'
    if q.exists():assert q.read_text()==adql
    q.write_text(adql)
    for it in range(3):
        try:
            if not file.exists():run(d,[])
            z=readcsv(file)
            if len(z)>=1800:raise ValueError('check truncation')
            return z
        except Exception as e:
            print('issue',label,it,type(e).__name__,flush=True)
            if it==2:raise
            if type(e) in (ValueError,RuntimeError,TimeoutError) and (d/'link').exists():
                (d/'link').replace(d/f'failed{it}')
            time.sleep(20*(it+1))
def process(item):
    j,s=item
    p=D/f'verified/{j}.csv'
    if p.exists():
        z=readcsv(p);assert [v['tic'] for v in z]==[v['tic'] for v in s]
        return z
    sky=[]
    for i in range(0,len(s),200):
        sky.extend(getquery(f'cone{j+i}',coords(s[i:i+200])))
    found={}
    for star in s:
        x,y=float(star['ra']),float(star['dec'])
        near=[]
        for r in sky:
            dx=(float(r['ra'])-x+180)%360-180
            dy=float(r['dec'])-y
            sep=3600*math.hypot(dx*math.cos(math.radians(y)),dy)
            if sep<=4:near.append((sep,r))
        if near:
            dst,rec=min(near,key=lambda t:t[0])
            found[star['tic']]=dict(distance_as=round(dst,4),**rec)
    ids=sorted(set(a['source_id'] for a in found.values()))
    print('matched',j,len(found),len(s),flush=True)
    assert len(ids)>.7*len(s)
    lookup=defaultdict(lambda:defaultdict(list))
    for k in ('nss_two_body_orbit','vari_classifier_result','vari_eclipsing_binary','vari_rotation_modulation'):
        q='SELECT source_id,'+tables[k]+' FROM gaiadr4.'+k+' WHERE source_id IN ('+','.join(ids)+')'
        for a in getquery(f'{k}_{j}',q):
            assert a['source_id'] in ids
            lookup[k][a['source_id']].append(a)
    out=[]
    for star in s:
        tid=star['tic']
        r=dict(tic=tid)
        for key in ('distance_as','source_id','ra','dec','phot_g_mean_mag'):r[key]=found.get(tid,{}).get(key,'')
        for k,fields in tables.items():
            vals=lookup[k][r['source_id']]
            r[k+'_checked']=int(bool(r['source_id']))
            if k=='nss_two_body_orbit':
                r['solutions']='|'.join(t['solution_type'] for t in vals)
                vals.sort(key=lambda t:(t['solution_type']=='EclipsingBinary','Orbital' not in t['solution_type']))
            for col in fields.split(','):r[col]=vals[0][col] if vals else ''
        r['eb_period']=1/float(r['frequency']) if r['frequency'] and float(r['frequency'])>0 else ''
        out.append(r)
    writecsv(p.with_suffix('.tmp'),out);p.with_suffix('.tmp').replace(p)
    print('done',j,len(out),[r['tic'] for r in out if 'Orbital' in r['solutions']],flush=True)
    return out
import math
def jobs():
    s=selection()
    ix=0
    while group:=list(itertools.islice(s,400)):
        yield ix,group
        ix+=len(group)
def main():
    (D/'verified').mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(2) as pool:
        queued=[pool.submit(process,item) for item in jobs()]
        rows=[r for job in queued for r in job.result()]
    writecsv(D/'strict.csv',rows)
if __name__=='__main__':main()
