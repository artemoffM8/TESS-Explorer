"""Offline crossmatch of 100,000 TESS apertures against twelve frozen catalog tables."""
from pathlib import Path
import argparse, csv, gzip, hashlib, io, itertools, json, math, re, time
from collections import Counter, defaultdict
import numpy as np
from scipy.spatial import cKDTree
from match import BASE, FIELDS, LABELS, RADIUS, entry, dist, table, write
from zhou import ZHOU

ROOT=BASE.parent
HASHES={'DSCT':'4fd47fb6eb216e054a2cc095a060e480e4e2efdbf1eb521f8d5b5f5ce938f776',
        'GDOR':'a87212b0924186a074ae1bbb09e3bd3dbb75dad6d43eb66cef74c05273e49bde',
        'EBP':'2fecc4c1cf291c64900d002456ebf8dd90accfa150eae4d64ed7e18947ad89ab',
        'Crossfield-2018':'4299236a379ec68c67a3cb999fd9186b5d220cb6c5bffa47f7ab7818f9336eaa'}
CROSS_URL='https://vizier.cfa.harvard.edu/viz-bin/VizieR-5?-source=J/ApJS/239/5/table3&EPIC='


def sphere(ra,dec):
    a,d=np.deg2rad(ra),np.deg2rad(dec)
    if not np.all((0<=a)&(a<=2*np.pi)&(np.abs(d)<=np.pi/2)):
        raise ValueError('Invalid sky position')
    return np.column_stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])


def existing(key,url,cache):
    # Return the same columns and names as match.saved.
    with gzip.open(cache,'rt',encoding='utf-8') as stream:
        rows=csv.reader(stream)
        assert next(rows)==['tic','ra','dec','period_d','label']
        for src,ra,dec,period,label in rows:
            kind={'unvetted':'unvetted','mast':'EB','villanova':'EB','kostov3':'EB',
                  'kostov4':'EB','pscomppars':'planet'}.get(key,label.split()[-1] if label else '')
            name=('TOI '+label if key in ['toi','exofop'] else label if key=='pscomppars' else f'TIC {src}')
            yield (src,ra,dec,period,kind,label,name,url,'')


def pulsators(cat,url,cache):
    # Parse Zhou using the same TIC and alias rules as zhou.py, entirely offline.
    with gzip.open(cache,'rt',encoding='utf-8-sig') as file:
        records=csv.reader(line for line in file if not line.startswith('#'))
        if cat!='EBP':next(records)
        for line in records:
            r=[word.strip() for word in line]
            if cat=='EBP':
                for idx in (3,4):
                    try:
                        if 0<=float(r[idx])<=360 and -90<=float(r[idx+1])<=90: break
                    except ValueError:pass
                else:raise ValueError(r)
                if idx==4:r.pop(2)
                ra,dec=r[3:5]
                label=','.join(r[6:]) if len(r)>6 else r[5]
            else:
                ra,dec=r[3].split()
                label=r[7]
            m=re.fullmatch(r'TIC\s*(\d+)',r[0])
            src=m[1] if m else ''
            yield (src,ra,dec,'',label,r[2],r[1] if r[1] not in ('','--') else r[0],url,
                   r[5]+' T' if r[5] and r[5][0].isdigit() else '')


def crossfield(cache):
    for r in table(cache):
        yield ('',r['_RA'],r['_DE'],r['Per'],'EB',r['EPIC'],'EPIC '+r['EPIC'],
               CROSS_URL+r['EPIC'],r['Kpmag']+' Kp')


def sources():
    for key,cat in LABELS.items():
        meta=json.loads((BASE/'snapshots'/f'{key}.json').read_text())
        cache=BASE/'snapshots'/f'{key}.csv.gz'
        yield cat,cache,meta['cache_sha256'],meta['rows'],meta['url'],existing(key,meta['url'],cache)
    for key,name in ZHOU.items():
        cache=BASE/f'{key}.csv.gz'
        url=f'https://zenodo.org/api/records/25402338/files/{name}/content'
        yield 'Zhou-'+key,cache,HASHES[key],dict(DSCT=154789,GDOR=71705,EBP=3955)[key],url,pulsators(key,url,cache)
    cache=BASE/'crossfield_2018_t3.csv'
    yield 'Crossfield-2018',cache,HASHES['Crossfield-2018'],184,CROSS_URL.split('&EPIC')[0],crossfield(cache)


def local(order):
    targets={r['tic']:r for r in order}
    if len(targets)!=len(order):raise ValueError('Duplicate target ID')
    ra,dec=np.array([[float(r[key]) for r in order] for key in ('ra','dec')])
    tree=cKDTree(sphere(ra,dec))
    max_chord=2*math.sin(math.radians(RADIUS/3600)/2)+1e-13
    out=[];stats=[]
    for cat,cache,sha,expected,url,data in sources():
        if hashlib.sha256(cache.read_bytes()).hexdigest()!=sha:
            raise ValueError(f'Checksum failed {cache}')
        n=npos=ntic=0;hits=[]
        while group:=list(itertools.islice(data,24000)):
            n+=len(group)
            pos=[i for i,r in enumerate(group) if r[1] and r[2]]
            npos+=len(pos)
            ntic+=sum(bool(r[0]) for r in group)
            angular={}
            if pos:
                a,d=np.array([[float(group[i][j]) for i in pos] for j in (1,2)])
                angular={i:ids for i,ids in zip(pos,tree.query_ball_point(sphere(a,d),r=max_chord)) if ids}
            for i,(src,x,y,per,kind,oid,name,link,mag) in enumerate(group):
                if src in targets:
                    hits.append(entry(targets[src],cat,name,x,y,per,kind,oid,link,src,mag))
                for j in angular.get(i,()):
                    if order[j]['tic']==src:continue
                    if dist(ra[j],dec[j],float(x),float(y))<=RADIUS:
                        hits.append(entry(order[j],cat,name,x,y,per,kind,oid,link,src,mag))
        if n!=expected:raise ValueError((cat,n,expected))
        row=dict(catalog=cat,file=str(cache.relative_to(BASE)),sha256=sha,source_rows=n,with_tic=ntic,with_radec=npos,
                 matched_rows=len(hits),matched_targets=len({z['tic'] for z in hits}),
                 exact_targets=len({z['tic'] for z in hits if z['relation']=='tic'}),
                 close_targets=len({z['tic'] for z in hits if close(z)}),url=url)
        stats.append(row);out+=hits
        print(cat,n,len(hits),row['matched_targets'],row['close_targets'],flush=True)
    return out,stats


def close(z):
    return z['relation']=='tic' or (z['distance_arcsec']!='' and z['distance_arcsec']<=21.)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--partial',action='store_true')
    args=parser.parse_args()
    start=time.monotonic()
    path=ROOT/('ingest/partial.csv' if args.partial else 'sample.csv')
    sample_data=path.read_bytes()
    order=list(csv.DictReader(io.StringIO(sample_data.decode('utf-8-sig'))))
    if not args.partial and len(order)!=100000: raise ValueError('Expected exactly 100000 TIC records')
    rows,stats=local(order)
    links=defaultdict(list)
    for z in rows:links[z['tic']].append(z)
    coverage=[];matched=[]
    for t in order:
        records=links[t['tic']]
        records.sort(key=lambda z:z['distance_arcsec'] or 0)
        matched.extend(records)
        coverage.append(dict(tic=t['tic'],sector=t['sector'],snapshots=len(stats),vizier=0,
                    exact_tic=sum(h['relation']=='tic' for h in records),
                    rows3=sum(h['distance_arcsec']!='' and h['distance_arcsec']<=3 for h in records),
                    rows21=sum(h['distance_arcsec']!='' and h['distance_arcsec']<=21 for h in records),
                    rows=len(records),close_or_tic=sum(close(h) for h in records),
                    close_or_tic_excl_unvetted=sum(close(h) and h['catalog']!='Kostov-2' for h in records)))
    suffix='_partial' if args.partial else ''
    write(BASE/f'coverage{suffix}.csv',list(coverage[0]),coverage)
    write(BASE/f'catalogs{suffix}.csv',list(stats[0]),stats)
    write(BASE/f'matches{suffix}.csv',FIELDS,matched)
    summary=dict(tics=len(order),source_tables=len(stats),source_rows=sum(r['source_rows'] for r in stats),
                 rows=len(matched),radius_arcsec=RADIUS,sample_sha256=hashlib.sha256(sample_data).hexdigest())
    for key in ('rows','exact_tic','rows3','rows21','close_or_tic','close_or_tic_excl_unvetted'):
        summary['targets_'+key]=sum(r[key]>0 for r in coverage)
    (BASE/f'summary{suffix}.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary,'elapsed',round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':main()
