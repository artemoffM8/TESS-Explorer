"""Re-extract two-component velocities from the archived Gaia DR4 transits."""
from pathlib import Path
import csv, hashlib, gzip, io, zipfile, json, os, sys
from concurrent.futures import ProcessPoolExecutor
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from astropy.io import fits
from astropy.time import Time
from profiles import fit,inputs,velocity_trials

D=Path(__file__).resolve().parent
def read(name):
    return list(csv.DictReader((D/'data'/name).open()))
def blob(key):
    path=D/'data/raw'/key
    data=gzip.decompress(path.with_suffix('.gz').read_bytes())
    meta=json.loads(path.with_suffix('.json').read_text())
    assert meta['status']==200 and not meta['result']
    assert hashlib.sha256(data).hexdigest()==meta['sha256']
    return data
def spectra(o):
    tic=o['tic']
    meta={}
    for prefix in ['rv_','sb2_']:
        if not (D/'data/raw'/(prefix+tic+'.gz')).exists():continue
        for row in csv.DictReader(io.StringIO(blob(prefix+tic).decode())):
            assert o['source_id']==row['source_id']
            meta[row['transit_id']]=row
    obs=[]
    with zipfile.ZipFile(io.BytesIO(blob('spec_'+tic))) as archive:
        for name in archive.namelist():
            assert o['source_id'] in name
            tid=name.rsplit('-',1)[1].split('.')[0]
            if tid not in meta or not meta[tid]['obs_time_rv']:continue
            with fits.open(io.BytesIO(archive.read(name))) as h:
                q=h[1].data
                x,y,e=[np.array(q[key],float) for key in ('wavelength','flux','flux_error')]
            obs.append((float(meta[tid]['obs_time_rv']),tid,x,y,e))
    times,ids,grid,Y,E=zip(*sorted(obs))
    assert np.all(np.asarray(grid)==grid[0]) and len(set(ids))==len(ids)
    t=Time(2455197.5,np.array(times),format='jd',scale='tcb').tdb.jd-2457000
    data=inputs(dict(flux=np.array(Y),flux_error=np.array(E)),grid[0])
    return t,ids,data
def process(args):
    o,mode=args
    tic=o['tic']
    dest=D/'data'/('rv_'+mode)/(tic+'.csv')
    dest.parent.mkdir(exist_ok=True)
    t,ids,base=spectra(o)
    if mode=='fit':
        short=next(r for r in read('init.csv') if r['tic']==tic)
        p,t0=float(short['p_fit']),float(short['t0_fit'])
    else:
        p,t0=float(o['inner_tdb_d']),float(o['inner_epoch_btjd'])
    phase=(t-t0)/p%1
    Z=-np.sin(2*np.pi*phase)
    groups=np.r_[0,np.cumsum(np.diff(t)>1)]
    out=[]
    for g in np.unique(groups):
        hold=groups==g
        q,ok,it,cost=fit(~hold,base,Z,np.zeros_like(t),np.ones(len(t),bool),fix={2:0,14:0})
        for j in np.flatnonzero(hold):
            with np.errstate(divide='ignore',invalid='ignore'):
                row=velocity_trials(q,j,base,Z)
            bound=int(abs(row['v12']-row['start12'])>=94.99)
            out.append(dict(tic=tic,id=ids[j],btjd=t[j],phase=phase[j],block=g,train_ok=ok,
                            train_evals=it,inner_K=q[1],width1=q[3],width2=q[15],
                            norm1=np.sum(q[4:7])+np.sum(q[8:12]),norm2=np.sum(q[16:19])+np.sum(q[20:24]),
                            edge1=bound,**row))
    with dest.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
    print(mode,tic,len(out),'training failures (epoch count)',sum(not r['train_ok'] for r in out),
          'edge hits',sum(r['edge1'] for r in out),flush=True)

if __name__=='__main__':
    modes=sys.argv[1:] or ['fit','seed']
    assert all(m in ('fit','seed') for m in modes)
    targets=sorted(read('orbits.csv'),key=lambda o:o['tic']!='311699919')
    with ProcessPoolExecutor(max_workers=4) as pool:
        list(pool.map(process,[(o,m) for m in modes for o in targets]))
