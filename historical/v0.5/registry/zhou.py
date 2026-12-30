"""Reproduce the angular crossmatch to the v14 Zenodo tables; retain quoted classifications."""
from match import *
ZHOU={"DSCT":"DSCT_Catalogz_V14.csv","GDOR":"GDOR_Catalogz_V14.csv","EBP":"EB_Pul_Catalogz_Full.csv"}
def load(cat):
    url=f"https://zenodo.org/api/records/25402338/files/{ZHOU[cat]}/content"
    cache=BASE/f"{cat}.csv.gz"
    if not cache.exists():
        local=BASE/"eb_pulsators.csv" if cat=="EBP" else BASE.parent/"variable"/"lookup"/f"{cat}.csv"
        data=local.read_bytes() if local.exists() else subprocess.check_output(["curl","-fsSL","--max-time","120",url])
        cache.write_bytes(gzip.compress(data,compresslevel=3,mtime=0))
    data=gzip.decompress(cache.read_bytes())
    rows=csv.reader(r for r in io.StringIO(data.decode('utf-8-sig')) if not r.startswith('#'))
    if cat!='EBP':
        next(rows)
    return rows,url,hashlib.sha256(data).hexdigest()

def zhou(order):
    from bisect import bisect_left,bisect_right
    targets={t['tic']:t for t in order}
    ordered=sorted((float(t['dec']),t['tic']) for t in order)
    declinations=[v[0] for v in ordered]
    results=[]
    stats={}
    for cat in ZHOU:
        rows,url,sha=load(cat)
        total=0
        for line in rows:
            total+=1
            r=[s.strip() for s in line]
            if cat=='EBP':
                # Some records have a second alias before the Gaia column.
                for idx in (3,4):
                    try:
                        if 0<=float(r[idx])<=360 and -90<=float(r[idx+1])<=90: break
                    except ValueError: pass
                else: raise ValueError(f'No coordinates in EBP row {total}')
                if idx==4: r.pop(2)
                ra,dec=r[3:5]
                label=','.join(r[6:]) if len(r)>6 else r[5]
            else:
                ra,dec=r[3].split()
                label=r[7]
            x,y=float(ra),float(dec)
            assert 0<=x<=360 and -90<=y<=90
            m=re.fullmatch(r'TIC\s*(\d+)',r[0])
            src=m[1] if m else ""
            ids=[src] if src in targets else []
            for dy,tic in ordered[bisect_left(declinations,y-RADIUS/3600):bisect_right(declinations,y+RADIUS/3600)]:
                if tic!=src and dist(x,y,float(targets[tic]['ra']),dy)<=RADIUS:
                    ids.append(tic)
            for tic in ids:
                results.append(entry(targets[tic],'Zhou-'+cat,r[1] if r[1] not in ('','--') else r[0],ra,dec,'',label,r[2],url,src,r[5]+' T' if r[5] and r[5][0].isdigit() else ''))
        stats[cat]=dict(rows=total,url=url,sha256=sha)
    (BASE/'zhou_sources.json').write_text(json.dumps(stats,indent=2)+'\n')
    return results

if __name__=="__main__":
    order=table(BASE.parent/'sample.csv')
    rows=zhou(order)
    write(BASE/'zhou_neighbors.csv',FIELDS,rows)
    print(Counter(r['catalog'] for r in rows))
    for r in rows:
        if r['relation']=='tic':
            print(r['tic'],r['catalog'],r['name'],r['distance_arcsec'],r['type'])
