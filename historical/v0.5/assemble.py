"""One output row per TIC. Keep raw one-sector estimates separate from timing ephemerides."""
from sample import BASE as D,read
import gzip,numpy as np,io,sys,csv,hashlib,time,collections,json,math,base64,struct
R=D/'results'
R.mkdir(exist_ok=True)
def js(p):return json.loads(p.read_bytes())
def put(p,d):p.write_text(json.dumps(d,ensure_ascii=False,allow_nan=False,separators=(',',':')))
def writer(p,head,data):
    with p.open('w',newline='') as h:
        w=csv.DictWriter(h,head,extrasaction='ignore');w.writeheader();w.writerows(data)
def readrows(path):
    with path.open(newline='') as h:yield from csv.DictReader(h)
def isclose(r):return r['relation']=='tic' or bool(r['distance_arcsec'] and float(r['distance_arcsec'])<=21)
def ids():
    folder=D/'base'
    test={a['source_id'] for a in read(folder/'all_tested_1839.csv')}
    known={a['source_id'] for a in read(folder/'candidate_catalogue_520.csv')}
    comp=read(folder/'compendium_2432.csv')
    assert len(test)==1839 and len(known)==520
    return test,known,{a['source_id'] for a in comp if a['source_id']},{a['TIC'] for a in comp if a['TIC']}
S='tic sector split tmag camera ccd ra dec n cadence_s flux teff radius period epoch_btjd duration_h depth_ppm snr score events dips noise_ppm bins passed n_repeated strong depth1_ppt secondary_ppt sec_phase sec_events sap_period sap_score sap_depth_ppm sap_pass sap_agree ls_n_clean ls_period ls_r2 ls_amp_ppt ls_forecast_r2 ls_stable sector2 period2 match pass2 phase_h strict maps map_sector box_status box_offset_px tables matches21_or_tic catalogs gaia_dr4 gaia_sep_arcsec gaia_dr4_class gaia_dr4_period dr4_nss_type dr4_nss_period dr4_nss_period_error dr4_rotation gaia_checked roberts_1839 roberts_520 compendium_2432 long_orbit url'.split()
def batches(end):
    with (D/'base/folds.txt').open() as f:
        g=readrows(D/'base/stars.csv')
        add=js(D/'base/extra.json')
        for i in range(0,100000,1000):
            b=[next(g) for k in range(1000)]
            yield i,b,f.read(272000),{r['tic']:add[r['tic']] for r in b if r['sector2']}
    for i in range(100000,end,1000):
        c=D/f'extra/chunks/{i}.json'
        ext={a['tic']:z for a,b,v,z in js(c) if z}
        batch=[]
        for a,b in zip(read(D/f'ingest/batches/{i}.csv'),read(D/f'chunks/{i}.csv'),strict=True):
            assert b['tic']==a['tic'] and b['sector']==a['sector']
            r={**a,**b,'cadence_s':1800,'flux':'KSPSAP_FLUX'}
            if r['passed']=='0':
                for k in ('depth1_ppt','secondary_ppt','sec_phase','sec_events'):r[k]=''
            z=ext.get(r['tic'],{})
            if z:r.update(sector2=z['sector'],period2=z['blind_period'],match=z['period_match'],pass2=z['blind_passed'],phase_h=z['phase_offset_h'],strict=int(z['blind_passed']==1 and z['strict_phase']==1))
            batch.append(r)
        yield i,batch,(D/f'folds/{i}.txt').read_text(),js(D/f'second/{i}.json')
def data(end):
    print('load matches',flush=True)
    cats=collections.defaultdict(list);viz=set()
    for chunk in range(0,end,100000):
        for z in readrows(D/f'registry/results/{chunk}.csv'):
            if isclose(z):cats[z['tic']].append(z)
    for z in readrows(D/'base/vizier.csv'):
        if isclose(z):cats[z['tic']].append(z)
    if (D/'registry/strong.txt').exists():
        viz.update((D/'registry/strong.txt').read_text().split())
        for z in readrows(D/'registry/strong.csv'):
            if isclose(z):cats[z['tic']].append(z)
    else:
        assert end!=1000000
        for f in (D/'registry/vizier').glob('batch*.csv'):
            for z in readrows(f):
                viz.add(z['tic'])
                if isclose(z):cats[z['tic']].append(z)
    ga={}
    for f in (D/'async/verified').glob('*.csv'):ga.update({r['tic']:r for r in read(f)})
    maps=collections.defaultdict(list)
    for d in [D/'base/maps',D/'pixels/registered/maps']:
        for f in sorted(d.glob('*.json')):
            m=js(f);z=m['result']
            maps[str(z['tic'])].append(dict(s=int(z['sector']),m=z['mode'],d=z['offset_px'],q=z['status'],u=z['url'],a=m['signal'],b=m['field'],x=z['x'],y=z['y'],tx=z['tic_x'],ty=z['tic_y'],w=z.get('warnings','')))
    return cats,viz,ga,maps
def blankval(v):return float(v) if v not in ('',None) else float('nan')
def integer(x):return int(x or 0)
def assemble(end):
    ticset=set();strict=set();strong=set()
    cats,viz,ga,maps=data(end)
    t0=time.monotonic()
    test,known,comp,comp_tic=ids()
    total=collections.Counter();rep=[];hints={};allmap={};other={};gdata={};long=[]
    primary=struct.Struct('<dBBBBfffffBBBB');detail=struct.Struct('<fffffff')
    assert primary.size==36 and detail.size==28
    with (R/'stars.csv').open('w',newline='') as stream,(R/'index.bin').open('wb') as index,(R/'chunks.html').open('w') as panel:
        w=csv.DictWriter(stream,S,extrasaction='ignore');w.writeheader()
        for i,b,folds,add in batches(end):
            block=bytearray();head=bytearray()
            if i%50000==0:print('rows',i,round(time.monotonic()-t0,1),flush=True)
            assert len(b)==1000 and len(folds)==272000
            for r in b:
                t=r['tic'];tid=int(t)
                assert 0 < tid < 2**53 and tid not in ticset;ticset.add(tid)
                m=maps.get(t,[])
                if m:allmap[t]=m
                box=next((v for v in m if v['s']==int(r['sector']) and v['m']=='box'),{})
                if not box and i>=100000:box=next((v for v in m if v['s']==int(r.get('sector2') or 0) and v['m']=='box'),{})
                r['map_sector']=box.get('s','')
                close=cats.get(t,[])
                if close:hints[t]=[[z[k] for k in ('catalog','name','period_d','type','distance_arcsec','relation')] for z in close]
                covered=(t in viz) if i>=100000 else int(r['tables'])==17
                r.update(maps=len(m),box_status=box.get('q',''),box_offset_px=box.get('d',''),tables=13+5*int(covered),matches21_or_tic=len(close),catalogs=' | '.join(dict.fromkeys(z['catalog'] for z in close)))
                g=ga.get(t,{})
                sid=g.get('source_id','') or r.get('gaia_dr4','')
                checked=bool(g.get('source_id'))
                r.update(gaia_dr4=sid,gaia_sep_arcsec=g.get('distance_as',''),gaia_dr4_class=g.get('classifier_best_class_name',r.get('gaia_dr4_class','')),gaia_dr4_period=g.get('eb_period',r.get('gaia_dr4_period','')),dr4_nss_type=g.get('solution_type',r.get('dr4_nss_type','')),dr4_nss_period=g.get('period',r.get('dr4_nss_period','')),dr4_nss_period_error=g.get('period_error',r.get('dr4_nss_period_error','')),dr4_rotation=g.get('best_rotation_period',r.get('dr4_rotation','')),gaia_checked=int(checked),
                   roberts_1839=int(sid in test) if sid else '',roberts_520=int(sid in known) if sid else '',compendium_2432=int(sid in comp or t in comp_tic))
                if sid:gdata[t]=[sid,r['gaia_dr4_class'],r['gaia_dr4_period'],r['dr4_nss_type'],r['dr4_nss_period'],r['dr4_nss_period_error'],r['gaia_sep_arcsec'],r['roberts_520'],r['compendium_2432'],r['dr4_rotation']]
                st=integer(r.get('strict'));active=integer(r['strong'])
                near=box.get('q')=='near'
                orbit=int(st and bool(r['dr4_nss_type']) and 'EclipsingBinary' not in r['dr4_nss_type'] and float(r['dr4_nss_period'] or 0)>max(30.,10*float(r['period'])))
                r['long_orbit']=orbit
                if orbit:long.append(r)
                if i>=100000 and active:strong.add(t)
                if st:
                    strict.add(t);rep.append(r)
                    total[box.get('q','unavailable')]+=1
                    if near:
                        total['near18']+=covered
                        total['near_clear']+=not close and covered
                        total['near_open']+=not close and covered and checked and not r['gaia_dr4_class'] and not r['gaia_dr4_period'] and not r['dr4_nss_type'] and not r['dr4_rotation']
                    total['near_long']+=near and orbit
                    total['gaia']+=checked
                for a in ('n','ls_n_clean','passed','strong','ls_stable','sap_pass','match','maps'):total[a]+=integer(r.get(a))
                if r.get('sector2'):
                    assert t in add and r['sector2']!=r['sector']
                    other[t]=[int(r['sector2']),round(float(r['period2']),8),r['phase_h'],add[t],integer(r['pass2'])]
                    total['again']+=integer(r['pass2'])*integer(r['match'])
                total['with_vizier']+=covered
                total['catalog_match']+=bool(close)
                total['mapped']+=bool(m)
                total['total']+=1
                w.writerow(r)
                flags=integer(r['passed'])+2*active+4*integer(r['ls_stable'])+8*st+16*integer(r['sap_agree'])+32*int(covered)+64*orbit+128*int(checked)
                loc=['','near','offset','border','uncertain'].index(r['box_status'])
                head+=primary.pack(tid,int(r['sector']),flags,loc,integer(r.get('sector2')),float(r['period']),float(r['snr']),float(r['ls_period']),float(r['ls_r2']),float(r['depth_ppm']),integer(r['n_repeated']),len(m),min(255,len(close)),integer(r['sap_pass']))
                block+=detail.pack(*(blankval(r[k]) for k in ('tmag','ra','dec','score','epoch_btjd','duration_h','ls_amp_ppt')))
            index.write(head)
            panel.write('<script type="application/octet-stream" id="z'+str(i//1000)+'">'+base64.b64encode(block).decode()+folds+'</script>\n')
    assert total['total']==len(ticset)==end
    if end==1000000:
        assert viz==strong and strict==ga.keys()
        assert len(other)==1900+sum(1 for _ in readrows(D/'extra/check.csv'))
        assert total['maps']==sum(len(x) for x in maps.values())
    total.update(strict=len(rep),long_orbit=len(long),extra=len(other))
    rep.sort(key=lambda r:(r['tic']!='355307957',r['box_status']!='near',not r['long_orbit'],r['matches21_or_tic']>0,-float(r['snr'])))
    writer(R/'repeats.csv',S,rep);writer(R/'long.csv',S,[r for r in rep if r['long_orbit']])
    writer(R/'candidates.csv',S,[r for r in rep if r['box_status']=='near' and r['tables']==18 and not r['matches21_or_tic'] and r['gaia_checked'] and not r['gaia_dr4_class'] and not r['gaia_dr4_period'] and not r['dr4_nss_type'] and not r['dr4_rotation']])
    payload=dict(counts=total,maps=allmap,ga=gdata,other=other,cats=hints)
    put(R/'summary.json',total);put(R/'atlas.json',payload);print(dict(total),'elapsed',round(time.monotonic()-t0,1),flush=True)
if __name__=='__main__':assemble(int(sys.argv[1]) if len(sys.argv)>1 else 1000000)
