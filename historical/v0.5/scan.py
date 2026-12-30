from scale import *
from profiles import profile,encode
from sample import header
A=HERE/'ingest/batches'
J=HERE/'folds'
def getstar(f,m):
    f.seek(int(m['offset']));data=f.read(int(m['length']))
    assert hashlib.sha256(data).hexdigest()==m['sha256']
    h,i=header(data,0);d,i=header(data,i)
    assert h['TICID']==m['tic'] and int(h['SECTOR'])==int(m['sector'])
    assert d['NAXIS1']=='56' and [d['TTYPE'+str(j)] for j in (1,3,4,6,8,9,10)]==['TIME','SAP_FLUX','KSPSAP_FLUX','QUALITY','SAP_X','SAP_Y','SAP_BKG']
    v=np.frombuffer(data,'>f8,>i4,>f4,>f4,>f4,>i4,>i4,>f4,>f4,>f4,V12',int(d['NAXIS2']),i)
    a={d['TTYPE'+str(j)]:v['f'+str(j-1)].astype(float if j!=6 else np.int64) for j in (1,3,4,6,8,9,10)}
    return a,h
def process_star(f,m):
    a,h=getstar(f,m)
    b=bls(a,'KSPSAP_FLUX');s=bls(a,'SAP_FLUX')
    try:z=wave(a)
    except (ValueError,np.linalg.LinAlgError,ZeroDivisionError,FloatingPointError) as ex:
        print('LS exception',m['tic'],str(ex),flush=True);raise
    raw=dict(tic=m['tic'],sector=m['sector'],teff=h.get('TEFF',''),radius=h.get('RADIUS',''),**b,
            sap_period=s['period'],sap_score=s['score'],sap_depth_ppm=s['depth_ppm'],sap_pass=s['passed'],sap_agree=int(abs(s['period']/b['period']-1)<.01))
    raw.update({'ls_'+k:v for k,v in z.items()})
    out={k:(f'{v:.11g}' if np.isfinite(v) else '') if isinstance(v,(float,np.floating)) else v for k,v in raw.items()}
    y=a['KSPSAP_FLUX'];t=a['TIME'];q=a['QUALITY'];p=z['period'];e=z['mid_btjd']+p*(.5+z['phase_max'])
    return out,encode(profile(t,y,b['period'],b['epoch_btjd'],q))+encode(profile(t,y,p,e,q))
def group(pair):
    start,ms=pair
    with (RAW/f'{start}.bin').open('rb') as f:
        out=[]
        for m in ms:
            try:out.append(process_star(f,m))
            except Exception:
                print('FAILED',start,m['tic'],flush=True);raise
        return out
def scan(jobs,first=100000,last=1000000):
    J.mkdir(exist_ok=True);C.mkdir(exist_ok=True)
    t0=time.monotonic();done=0;elapsed=0
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for i in range(first,last,1000):
            dest=C/f'{i}.csv';src=A/f'{i}.csv';fold=J/f'{i}.txt'
            if dest.exists() and fold.exists():continue
            while not src.exists():time.sleep(2)
            ms=readcsv(src);assert len(ms)==1000
            t=time.monotonic()
            out=[r for g in pool.map(group,[(i,ms[j:j+10]) for j in range(0,len(ms),10)]) for r in g]
            rows=[r[0] for r in out]
            assert [r['tic'] for r in rows]==[m['tic'] for m in ms]
            fold.write_text(''.join(r[1] for r in out));assert fold.stat().st_size==272000
            writecsv(dest.with_suffix('.tmp'),rows);dest.with_suffix('.tmp').replace(dest)
            done+=1000;elapsed+=time.monotonic()-t
            print(i+1000,round(time.monotonic()-t0,1),round(done/elapsed,1),sum(r['strong'] for r in rows),sum(r['ls_stable'] for r in rows),flush=True)
if __name__=='__main__':scan(*map(int,sys.argv[1:]))
