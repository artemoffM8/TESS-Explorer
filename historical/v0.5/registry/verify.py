"""Generate neighbors.csv and coverage.csv. Never interpret a missing batch as a null match."""
from match import *
from urllib.parse import quote

NAMES={"B/vsx/vsx":"VSX","I/358/vclassre":"Gaia-DR3","I/358/veb":"Gaia-EB","II/366/catv2021":"ASAS-SN","J/MNRAS/519/5271/table":"ASAS-SN-g"}
def to_entry(t,code,data):
    name=NAMES[code]
    a=data.get('RAJ2000',data.get('RA_ICRS'))
    d=data.get('DEJ2000',data.get('DE_ICRS'))
    query=f"https://vizier.cfa.harvard.edu/viz-bin/VizieR-5?-source={code}&"
    if name=="VSX":
        oid=data['OID']
        link=f"https://vsx.aavso.org/index.php?view=detail.top&oid={oid}"
        per=data['Period'] if not data['l_Period'] else ''
        return entry(t,name,data['Name'],a,d,per,data['Type'],oid,link,'',(data['max']+' '+data['n_max']).strip())
    if name.startswith('Gaia'):
        src=data['Source']
        freq=data.get("Freq")
        per=round(1./float(freq),12) if freq and float(freq)>0 else ''
        mag=data.get('magModRef','')
        return entry(t,name,'Gaia DR3 '+src,a,d,per,data.get('Class','ECL'),src,query+'Source='+src,'',mag+' G' if mag else '')
    if name=='ASAS-SN':
        label=data['ASASSN-V']
        return entry(t,name,'ASASSN-V '+label,a,d,data['Per'],data['Type'],label,query+'ASASSN-V='+quote(label,safe=""),data['TIC'],data['Vmag']+' V')
    label=data['ASAS-SN']
    return entry(t,name,label,a,d,data['P'],data['Class'],label,query+'ASAS-SN='+quote(label,safe=""),'',data['gmag']+' g')

def parse(group,path):
    blob=path.read_bytes()
    text=gzip.decompress(blob).decode("utf-8",errors="strict")
    if 'Error=' in text or 'Warning=' in text:
        raise ValueError(f'Check {path.name} for VizieR messages')
    date=re.search(r'#INFO\s+request_date=(\S+)',text)[1]
    prot=dict(file=path.name,request_date=date,sha256=hashlib.sha256(blob).hexdigest(),
              n=len(group),url=url_for(group))
    coords=re.findall(r'^#INFO\s+-c=([0-9.]+)([+-][0-9.]+),rs=120\.',text,flags=re.M)
    if len(coords)!=len(group):
        raise ValueError(f'{path.name} returned {len(coords)} / {len(group)} coordinates')
    for t,(a,d) in zip(group,coords):
        assert dist(float(t['ra']),float(t['dec']),float(a),float(d))<0.02
    catalog=None
    fields=None
    output=[]
    names=Counter()
    for line in text.splitlines():
        if line.startswith('#Name: '):
            catalog=line[7:].strip()
            fields=None
            if catalog in NAMES:
                names[catalog]+=1
        elif line.startswith('_q\t'):
            fields=line.split('\t')
        elif fields and re.match(r'^ *\d+\t',line):
            row=dict(zip(fields,[s.strip() for s in line.split('\t')]))
            # _q is the serial number of each (position, table) pair in multi-table TSV.
            number=int(row['_q'])-1
            ti,si=divmod(number,len(NAMES))
            if SOURCES[si]!=catalog:
                raise ValueError(f"Unexpected table order: {catalog} {ti} {si}")
            hit=to_entry(group[ti],catalog,row)
            if abs(hit['distance_arcsec']-float(row['_r']))>0.15:
                raise ValueError((path,hit,row['_r']))
            output.append(hit)
    assert all(names[key]==len(group) for key in NAMES),(path,names)
    return output,prot

def main():
    order=make_order()
    rows=saved(order)
    write(BASE/'snapshot_matches.csv',FIELDS,rows)
    coverage={t['tic']:{k:t[k] for k in ('tic','sector','split','tmag','ra','dec')} for t in order}
    for v in coverage.values():
        v.update(radius_arcsec=RADIUS,snapshots=8,vizier=0,exact_tic=0,rows_3arcsec=0,rows_21arcsec=0,rows_120arcsec=0)
        v.update({k:0 for k in LABELS.values()})
        v.update({k:'' for k in NAMES.values()})
    batches=[]
    for start in range(0,len(order),SIZE):
        file=CACHE/f'batch{start:04d}.tsv.gz'
        if not file.exists():
            if "--partial" in sys.argv:
                continue
            raise FileNotFoundError(file)
        group=order[start:start+SIZE]
        extra,prot=parse(group,file)
        for t in group:
            coverage[t['tic']].update(vizier=len(NAMES),**{k:0 for k in NAMES.values()})
        batches.append(prot)
        rows+=extra
    for r in rows:
        rec=coverage[r['tic']]
        rec[r['catalog']]+=1
        rec['exact_tic']+=r['relation']=='tic'
        for rad in (3,21,120):
            if r['distance_arcsec']!='' and r['distance_arcsec']<=rad:
                rec[f'rows_{rad}arcsec']+=1
    index={t["tic"]:i for i,t in enumerate(order)}
    rows.sort(key=lambda r:(index[r['tic']],r['distance_arcsec'] or 0,r['catalog']))
    write(BASE/'neighbors.csv',FIELDS,rows)
    write(BASE/'coverage.csv',list(next(iter(coverage.values()))),coverage.values())
    (BASE/'requests.json').write_text(json.dumps(batches,indent=2)+'\n')
    print(f'{len(rows)} rows, {sum(c["vizier"]>0 for c in coverage.values())}/{len(order)} VizieR')
    print(Counter(r['catalog'] for r in rows))

if __name__=="__main__":
    main()
