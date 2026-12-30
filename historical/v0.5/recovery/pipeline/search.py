"""Blind BLS and paired injections for TESS Explorer. See protocol.md."""
from pathlib import Path
import argparse, csv, hashlib, os, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.ndimage import median_filter
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares

HERE=Path(__file__).resolve().parent
RAW=HERE/'raw'
OUT=HERE/'results'
HARD=1073766143
FLAG=1<<29
METHODS=('hard','clean','weight')
FREQ=np.linspace(1/10.25,1/1.35,2301)
PER=1/FREQ
DUR=np.array([1.5,2.,3.,4.])/24
SEED=40962026

def writecsv(file, rows):
    file.parent.mkdir(exist_ok=True,parents=True)
    with file.open('w',newline='',encoding='utf-8') as f:
        out=csv.DictWriter(f,list(rows[0]))
        out.writeheader();out.writerows(rows)

def readcsv(file):
    with file.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))

def readstar(row):
    path=RAW/row['filename']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==row['sha256']
    with fits.open(path) as hd:
        h,d=hd[0].header,hd[1].data
        assert int(h['TICID'])==int(row['tic']) and int(h['SECTOR'])==int(row['sector'])
        a={key:np.asarray(d[key],dtype=np.int64 if key in ['CADENCENO','QUALITY'] else float).copy() for key in d.names}
        a['meta']={k:h.get(k) for k in ['RA_OBJ','DEC_OBJ','RADIUS','TEFF','TESSMAG','TICID','CAMERA','CCD','SECTOR']}
    return a

def centered(t,p,t0):
    return (t-t0+p*.5)%p-.5*p

def robust(x):
    return max(1e-10,1.4826*np.median(np.abs(x-np.median(x))))

def prepare(a,method,flux='SAP_FLUX'):
    t,y,q=a['TIME'],a[flux],a['QUALITY']
    use=np.isfinite(y)&np.isfinite(t)&((q&HARD)==0)
    if method=='clean': use&=(q&FLAG)==0
    idx=np.flatnonzero(use)
    assert np.all(np.diff(a['CADENCENO'][idx])>0)
    # Group by actual frame number to avoid binning across gaps.
    bins=a['CADENCENO'][idx]//3
    _,first,num=np.unique(bins,return_index=True,return_counts=True)
    first,num=first[num>=2],num[num>=2]
    assert np.all(num<=3)
    ix=idx[np.minimum(first[:,None]+np.arange(3),first[:,None]+num[:,None]-1)]
    tm=(t[ix].sum(axis=1)-np.where(num==2,t[ix[:,2]],0))/num
    flagged=(q[ix]&FLAG)!=0
    frac=(flagged.sum(axis=1)-(num==2)*flagged[:,2])/num
    w=(1-.75*frac) if method=='weight' else np.ones(len(tm))
    slices=np.split(np.arange(len(tm)),np.where(np.diff(tm)>.10)[0]+1)
    return tm,ix,num,w,slices,frac

def process(y,prep):
    t,ix,num,w,slices,frac=prep
    b=y[ix]
    f=np.median(b,axis=1)
    pair=(num==2)
    f[pair]=.5*(b[pair,0]+b[pair,1])
    f=f/np.median(f)-1
    r=f.copy()
    for sel in slices:
        r[sel]-=median_filter(f[sel],size=min(109,(len(sel)//2)*2+1),mode='reflect')
    sigma=robust(r)
    return np.clip(r,-15*sigma,15*sigma),sigma

def events(t,y,w,p,t0,d):
    k=np.rint((t-t0)/p).astype(int)
    delta=t-t0-k*p
    inside=np.abs(delta)<d/2
    hits=[]
    for epoch in np.unique(k[inside]):
        on=inside&(k==epoch)
        if on.sum()<3: continue
        off=(k==epoch)&(abs(delta)>d*.75)&(abs(delta)<d*1.6)
        level=np.median(y[off]) if off.sum()>=4 else 0.
        depth=level-np.average(y[on],weights=w[on])
        hits.append((int(epoch),int(on.sum()),float(depth)))
    return hits

def predict(t,y,w,sigma):
    # Subtract offset for numerical accuracy in the BLS folding kernel.
    bls=BoxLeastSquares(t-t[0],y,dy=sigma/np.sqrt(w))
    result=bls.power(PER,DUR,objective='snr',oversample=6)
    arr=np.asarray(result.power)
    assert np.isfinite(arr).all()
    top=np.argmax(arr)
    fine=FREQ[top]+np.arange(-12,13)*(FREQ[1]-FREQ[0])/10
    fine=fine[(fine>=FREQ[0])&(fine<=FREQ[-1])]
    result=bls.power(1/fine,DUR,objective='snr',oversample=12)
    j=int(np.argmax(result.power))
    p,t0,d,dep,snr=map(float,(result.period[j],result.transit_time[j]+t[0],result.duration[j],result.depth[j],result.power[j]))
    score=(snr-np.median(arr))/robust(arr)
    hits=events(t,y,w,p,t0,d)
    return dict(period=p,epoch_btjd=t0,duration_h=24*d,depth_ppm=dep*1e6,
                snr=snr,score=float(score),events=len(hits),dips=sum(z[2]>0 for z in hits),
                noise_ppm=sigma*1e6,bins=len(t))

def tasks(tic,t):
    g=np.random.default_rng([SEED,tic])
    start=t[0];mid=.5*(t[0]+t[-1])
    for bi,(lo,hi) in enumerate(((1.6,3.5),(3.5,6.5),(6.5,9.8))):
        for repeat in range(2):
            p=g.uniform(lo,hi);epoch=start+g.uniform(0,p)
            ref=epoch+round((mid-epoch)/p)*p
            inside=np.abs(centered(t,p,epoch))<(1/24)
            for depth in (500,1500,5000):
                yield (bi,repeat,p,ref,depth,inside)

def runstar(row,flux="SAP_FLUX"):
    a=readstar(row);tic=int(row['tic'])
    t=a['TIME'];y=a[flux]
    masks={m:prepare(a,m,flux) for m in METHODS}
    base=dict(tic=tic,sector=int(row['sector']),split=row['split'])
    g=np.random.default_rng([SEED+1,tic])
    signs=g.choice([-1,1],(6,int((t[-1]-t[0])*2)+2))
    records=[]
    todo=list(tasks(tic,t))
    draws=[y*(1-inside*dep/1e6) for b,r,p,ref,dep,inside in todo]
    for method,mat in masks.items():
        if method!='hard' and not np.any(masks["hard"][-1]):
            records.extend([dict(z,method=method) for z in records if z['method']=='hard'])
            continue
        tm,_,_,w,_,_=mat
        residual,noise=process(y,mat)
        def record(kind,i,out,band='',truth='',ref='',depth=''):
            pe=te=alias=''
            if kind=='inject':
                pe=abs(out['period']/truth-1)
                te=abs(centered(ref,out['period'],out['epoch_btjd']))*24
                alias='half' if abs(2*out['period']/truth-1)<.01 else 'double' if abs(out['period']/(2*truth)-1)<.01 else ''
            records.append(dict(**base,method=method,kind=kind,trial=i,band=band,true_period=truth,
                                true_epoch=ref,true_depth=depth,**out,period_error=pe,epoch_error_h=te,alias=alias))
        record('real',0,predict(tm,residual,w,noise))
        for i,s in enumerate(signs):
            signed=residual*s[((tm-t[0])*2).astype(int)]
            record('control',i,predict(tm,signed,w,noise))
        for i,(band,rep,p,ref,dep,inside) in enumerate(todo):
            r,sigma=process(draws[i],mat)
            record('inject',i,predict(tm,r,w,sigma),band,p,ref,dep)
    assert len(records)==75
    return records

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--jobs',type=int,default=6)
    parser.add_argument('--det',action='store_true',help='Exploratory robustness test on DET_FLUX')
    args=parser.parse_args()
    flux='DET_FLUX' if args.det else 'SAP_FLUX'
    prefix='det_' if args.det else ''
    sample=readcsv(HERE/'sample.csv')
    assert len(set(r['tic'] for r in sample))==len(sample)==10000
    start=time.monotonic();records=[]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futures=[pool.submit(runstar,r,flux) for r in sample]
        for j,f in enumerate(as_completed(futures)):
            data=f.result()
            writecsv(HERE/'cache'/f"{prefix}{data[0]['tic']}.csv",data)
            records+=data
            if (j+1)%10==0 or j==0:
                print(j+1,'/ 10000',round(time.monotonic()-start,1),'s',flush=True)
    records.sort(key=lambda r:(r['tic'],r['method'],r['kind'],r['trial']))
    writecsv(OUT/(prefix+'search.csv'),records)
    print('Wrote',len(records),'rows',flux)

if __name__=='__main__':main()
