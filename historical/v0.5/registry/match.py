"""Crossmatch all sample coordinates against response snapshots and TIC lists."""
from query import *
from collections import defaultdict, Counter
import math, io

RADIUS=120.
FIELDS='tic sector catalog name ra dec distance_arcsec period_d type oid url source_tic mag split target_ra target_dec target_tmag relation'.split()
LABELS={"exofop":"ExoFOP","toi":"TOI","pscomppars":"PSCompPars","mast":"MAST-EB","villanova":"Villanova","kostov3":"Kostov-3","kostov4":"Kostov-4","unvetted":"Kostov-2"}
def write(path, fields, data):
    tmp=path.with_suffix(".tmp")
    with tmp.open("w",encoding='utf-8',newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=fields)
        writer.writeheader()
        writer.writerows(data)
    tmp.replace(path)
def dist(x,y,a,d):
    dr=math.radians(x-a)
    dd=math.radians(y-d)
    h=math.sin(dd/2)**2+math.cos(math.radians(y))*math.cos(math.radians(d))*math.sin(dr/2)**2
    return math.degrees(2*math.asin(math.sqrt(min(1.,h))))*3600
def entry(t,catalog,name,ra,dec,period='',kind='',oid='',url='',source='',mag=''):
    r=dist(float(t['ra']),float(t['dec']),float(ra),float(dec)) if ra and dec else None
    status='tic' if t['tic']==source else 'angular'
    return dict(zip(FIELDS,[t['tic'],t['sector'],catalog,name,ra,dec,'' if r is None else round(r,4),period,kind,oid,url,source,mag,t['split'],t['ra'],t['dec'],t['tmag'],status]))
def saved(order):
    targets={r['tic']:r for r in order}
    zones=defaultdict(list)
    for t in order:
        x,y=float(t['ra']),float(t['dec'])
        for cell in range(math.floor(10*(y-RADIUS/3600)),math.floor(10*(y+RADIUS/3600))+1):
            zones[cell].append((t['tic'],x,y))
    rows=[]
    for key,catalog in LABELS.items():
        path=BASE/'snapshots'/(key+'.csv.gz')
        meta=json.loads(path.with_suffix('').with_suffix('.json').read_text())
        assert hashlib.sha256(path.read_bytes()).hexdigest()==meta['cache_sha256']
        with gzip.open(path,'rt',encoding='utf-8') as stream:
            reader=csv.reader(stream)
            next(reader)
            for source,ra,dec,period,label in reader:
                ids=[source] if source in targets else []
                if ra and dec:
                    d=float(dec)
                    for tic,x,y in zones[math.floor(d*10)]:
                        if tic!=source and abs(d-y)<=RADIUS/3600 and dist(x,y,float(ra),d)<=RADIUS:
                            ids.append(tic)
                for tic in ids:
                    kind={'unvetted':'unvetted','mast':'EB','villanova':'EB','kostov3':'EB','kostov4':'EB','pscomppars':'planet'}.get(key,label.split()[-1] if label else '')
                    name=('TOI '+label if key in ['toi','exofop'] else label if key=='pscomppars' else f'TIC {source}')
                    rows.append(entry(targets[tic],catalog,name,ra,dec,period,kind,label,meta['url'],source))
    return rows

if __name__=="__main__":
    order=make_order()
    rows=saved(order)
    write(BASE/'snapshot_matches.csv',FIELDS,rows)
    for v in rows:
        if v['relation']=='tic' or v['tic'] in {r['tic'] for r in order[:50]}:print(v['tic'],v['catalog'],v['name'],v['distance_arcsec'],v['period_d'])
