"""Reproduce the fixed stage-strong recovery experiment locally. Nothing is downloaded."""
import os,sys
sys.dont_write_bytecode=True
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
from select_stars import *
sys.path.insert(0,str(R/'pipeline'))
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from itertools import groupby
import scan
import time,math
P=2.4176
D=(0.,.078,.010,.003)
SHAPE=json.loads((R/'shapes.json').read_bytes())
LOCK='356982c358fddaaca59ef937de5f4a8cdad1e1914bcb2d0a89da6967a7d8e91c'
COLUMNS=['TIME','KSPSAP_FLUX','QUALITY']
def verify():
    assert h((R/'plan.json').read_bytes())==LOCK
    info=json.loads((R/'plan.json').read_bytes())
    for k,v in info['files'].items():
        p=R/'pipeline'/k[3:] if k.startswith('../') else R/k
        assert h(p.read_bytes())==v,k
    return read(R/'manifest.csv')
def pull(ms):
    compressed=R/'inputs.npz'
    if compressed.exists():
        assert h(compressed.read_bytes())==(R/'inputs.sha256').read_text().strip()
        with np.load(compressed,allow_pickle=False) as z:
            assert list(z['tic'])==[int(m['tic']) for m in ms]
            ix=z['offsets'];x={k:z[k] for k in COLUMNS}
            return [{k:x[k][a:b].astype(float if k!='QUALITY' else np.int64) for k in COLUMNS} for a,b in zip(ix[:-1],ix[1:])]
    # Read each pack once, seek directly to selected FITS, verify hashes using the unmodified reader.
    rows=[];checks={m['start']:m['sha256'] for m in read(R/'batches.csv')}
    for start,g in groupby(ms,key=lambda m:m['start']):
        batch=B/f'ingest/batches/{start}.csv'
        assert h(batch.read_bytes())==checks[start]
        sel=sorted(read(batch),key=lambda r:rank(r['tic']))[:10]
        with (B/f'raw/{start}.bin').open('rb') as f:
            for a,m in zip(sel,g,strict=True):
                assert a['tic']==m['tic'] and a['sha256']==m['sha256']
                data,head=scan.getstar(f,m)
                rows.append({k:data[k] for k in COLUMNS})
    ix=np.cumsum([0]+[len(a['TIME']) for a in rows])
    z={k:np.concatenate([a[k] for a in rows]).astype(t) for k,t in zip(COLUMNS,['<f8','<f4','<i4'])}
    for k in COLUMNS:
        assert np.array_equal(z[k],np.concatenate([a[k] for a in rows]),equal_nan=True)
    np.savez_compressed(compressed,tic=np.array([int(m['tic']) for m in ms]),offsets=ix,**z)
    (R/'inputs.sha256').write_text(h(compressed.read_bytes())+'\n')
    print('Compressed sample',compressed.stat().st_size,flush=True)
    return rows
def shape(t,e):
    subs=t[:,None]+((np.arange(15)+.5)/15-.5)*(.5/24)
    def attenuation(j):
        a=SHAPE[j]
        dx=abs((subs-e-P*.503*j+P/2)%P-P/2)*24
        return np.interp(dx,a['h'],a['profile'],right=0).mean(axis=1)
    return attenuation(0)+(.011/.078)*attenuation(1)
def classify(p):
    for k,r in [('P',1.),('P/2',.5),('2P',2.),('P/3',1/3),('3P',3.),('2P/3',2/3),('3P/2',1.5),('4P',4.)]:
        if abs(p/(P*r)-1)<=.01:return k
    return 'other'
def process(item):
    m,a=item;t=a['TIME'];y=a['KSPSAP_FLUX']
    epoch=t[np.isfinite(t)][0]+float(m['phase'])*P
    keep=np.isfinite(t)&np.isfinite(y)&((a['QUALITY']&24319)==0)
    mid=(t[keep][0]+t[keep][-1])/2
    true=epoch+round((mid-epoch)/P)*P
    v=shape(t,epoch)
    out=[]
    for depth in D:
        flux=y if not depth else y*(1-depth*v)
        result=scan.bls(dict(a,KSPSAP_FLUX=flux),'KSPSAP_FLUX')
        p=result['period']; start=result['epoch_btjd']
        phase=abs((start-true+p/2)%p-p/2)*1440
        kind=classify(p)
        out.append(dict(tic=m['tic'],sector=m['sector'],tmag=m['tmag'],phase=m['phase'],input_depth=depth,
                 input_epoch_btjd=true,recovered_d=p,reported_epoch_btjd=start,phase_error_min=phase,
                 peak=kind,strong=int(result['strong']),period_ok=int(result['strong'] and kind=='P'),
                 recovered=int(result['strong'] and kind=='P' and phase<=90),
                 alias_strong=int(result['strong'] and kind not in ('P','other')),
                 **{k:result[k] for k in ('passed','n_repeated','snr','score','noise_ppm','bins','events','dips','duration_h','depth_ppm')}))
    return out
def main():
    ms=verify(); t=time.monotonic();inputs=pull(ms)
    print('Cut',scan.cut,'n',len(ms),'prepared in',round(time.monotonic()-t,2),flush=True)
    out=[]
    with ProcessPoolExecutor(max_workers=2) as pool:
        for i,v in enumerate(pool.map(process,zip(ms,inputs,strict=True),chunksize=5),1):
            out+=v
            if i%100==0:print(i,round(time.monotonic()-t,2),flush=True)
    assert len(out)==4000
    write(R/'trials.csv',out)
    for d in D:
        group=[q for q in out if q['input_depth']==d]
        print(d,'strong',sum(q['strong'] for q in group),'period',sum(q['period_ok'] for q in group),'recovered',sum(q['recovered'] for q in group))
if __name__=='__main__':main()
