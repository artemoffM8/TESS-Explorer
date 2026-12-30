"""Diagnostic at fixed, independently measured BLS periods. No selection is changed."""
from pathlib import Path
import os,sys
sys.dont_write_bytecode=True
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
U=Path(__file__).absolute().parent
D=U.parent
sys.path.insert(0,str(D if (D/'search.py').exists() else D/'recovery/pipeline'))
import search as s
import numpy as np
from scipy.ndimage import median_filter
from astropy.io import fits
from io import BytesIO
import csv,hashlib,json

def rows(path):
    with path.open(newline='') as f: yield from csv.DictReader(f)

def write(path,rows,keys=None):
    tmp=path.with_suffix('.tmp')
    with tmp.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys or list(rows[0]));w.writeheader()
        for row in rows:
            w.writerow({k:f'{v:.13g}' if isinstance(v,(float,np.floating)) else v for k,v in row.items()})
    tmp.replace(path)

def lightcurve(blob,m,col,cad):
    assert hashlib.sha256(blob).hexdigest()==m['sha256']
    with fits.open(BytesIO(blob),memmap=False) as ff:
        h,d=ff[0].header,ff[1].data
        assert int(h['TICID'])==int(m['tic']) and int(h['SECTOR'])==int(m['sector'])
        assert abs(float(ff[1].header['TIMEDEL'])*86400-cad)<1
        keys=['TIME',col,'QUALITY']+(['CADENCENO'] if cad==200 else [])
        return {k:d[k].astype(np.int64 if k in ('QUALITY','CADENCENO') else float) for k in keys}

def detrend(a,col,cad):
    # Reproduce the original preparation up to, but NOT including, winsorisation.
    y=a[col];assert cad in (1800,600,200)
    if cad==200:
        t,ix,num,w,slices,frac=s.prepare(a,'clean',col)
        b=y[ix];f=np.median(b,axis=1)
        pair=num==2;f[pair]=.5*(b[pair,0]+b[pair,1])
    else:
        mask=np.isfinite(a['TIME'])&np.isfinite(y)&((a['QUALITY']&24319)==0)
        t=a['TIME'][mask];f=y[mask]
        slices=np.split(np.arange(len(t)),np.flatnonzero(np.diff(t)>.10)+1)
    assert np.all(np.diff(t)>0)
    y=f/np.median(f)-1;d=y.copy()
    for r in slices:
        d[r]-=median_filter(y[r],size=min(37 if cad==1800 else 109,(len(r)//2)*2+1),mode='reflect')
    sig=s.robust(d)
    return t,y,d,sig

def centres(t,d,p,e,w):
    # Circular running median of untrimmed residuals, support spanning 0.50 eclipse duration.
    # B is searched independently in EACH sector. No use of time/phase from the other sector.
    ph=((t-e)/p)%1;ii=np.argsort(ph);x=np.r_[ph[ii]-1,ph[ii],ph[ii]+1]
    y=np.tile(d[ii],3)
    steps=int(np.ceil(8*p/w));grid=np.arange(steps)/steps
    L=np.searchsorted(x,grid-.25*w/p);R=np.searchsorted(x,grid+.25*w/p)
    count=R-L
    q=np.arange(max(count));vals=y[L[:,None]+q]
    vals[q[None,:]>=count[:,None]]=np.inf;vals.sort(axis=1)
    k=np.arange(steps)
    score=.5*(vals[k,count//2]+vals[k,np.maximum(0,(count-1)//2)])
    dist=np.minimum(grid,1-grid)
    def find(mask,default):
        for lim in [max(5,int(.45*len(t)*.5*w/p)),3,1]:
            ok=mask&(count>=lim)
            if np.any(ok):
                i=int(np.argmin(np.where(ok,score,np.inf)))
                return float(grid[i])
        return default
    local=find(dist<=.45*w/p,0.)
    return (local+.5)%1-.5,find(dist>max(1.7*w/p,.08),.5)

def event_measure(t,y,d,p,e,w,sig):
    # Depth uses each event's own unfiltered normalized flux and two local shoulders.
    # Require coverage on both sides. A median over cycles resists outliers and isolated events.
    delta=s.centered(t,p,e);core=abs(delta)<=.25*w
    k=np.rint((t-e)/p).astype(int);epoch=np.unique(k[core]);depth=[];det=[];clip=[];nc=[];frac=[]
    for n in epoch:
        i=k==n;on=core&i
        left=i&(delta<-.85*w)&(delta>=-1.6*w)
        right=i&(delta>.85*w)&(delta<=1.6*w)
        if not (left.any() and right.any()):continue
        side=left|right
        if side.sum()<3:continue
        dep=np.median(y[side])-np.median(y[on])
        depth.append(dep);det.append(-np.median(d[on]));clip.append(-np.median(np.clip(d[on],-15*sig,15*sig)))
        nc.append(1/on.sum()+1/side.sum());frac.append(np.mean(d[on]<-15*sig))
    # No depth is reported if there are no events with adequate coverage.
    if not depth:return dict(n=0,dips=0,depth_ppt='',se_ppt='',det_ppt='',clip_ppt='',clip_frac='',ok=0)
    n=len(depth);med=float(np.median(depth))
    err=1.2533*max(s.robust(np.asarray(depth)),1.2533*sig*np.sqrt(np.median(nc)))/np.sqrt(n)
    hits=int(sum(v>.35*max(med,0) for v in depth));d0=float(np.median(det))
    return dict(n=n,dips=hits,depth_ppt=med*1000,se_ppt=err*1000,det_ppt=d0*1000,
                clip_ppt=np.median(clip)*1000,clip_frac=np.mean(frac),
                ok=int(n>=3 and hits>=max(3,.65*n) and med>=5*err and d0>=.4*med))

def side(a,b):
    if not(a['ok'] and b['ok']):return 'unclear'
    def wins(x,y):
        return (x['depth_ppt']>1.3*y['depth_ppt'] and x['det_ppt']>1.2*y['det_ppt']
                and x['depth_ppt']-y['depth_ppt']>3*np.hypot(x['se_ppt'],y['se_ppt']))
    return 'B' if wins(b,a) else 'A' if wins(a,b) else 'similar'

def measure(a,col,cad,p,e,h):
    t,y,d,sig=detrend(a,col,cad)
    w=h/24;fa,fb=centres(t,d,p,e,w)
    A=event_measure(t,y,d,p,e+fa*p,w,sig)
    B=event_measure(t,y,d,p,e+fb*p,w,sig)
    result=dict(period=p,epoch_btjd=e,duration_h=h,mid_btjd=(t[0]+t[-1])/2,noise_ppm=sig*1e6,
                limit_ppt=15000*sig,a_phase=fa,b_phase=fb,
                **{'a_'+k:v for k,v in A.items()},**{'b_'+k:v for k,v in B.items()},deeper=side(A,B))
    # Controlled, exploratory check only when B looks deeper. Repeat the blind period search
    # without clipping. A comparison is made to both troughs at the midpoint of this sector.
    extra=dict(clip_replay='',unclip_period='',unclip_epoch_btjd='',unclip_to_a_h='',unclip_to_b_h='',unclip_b=0)
    if result['deeper']=='B':
        original=s.predict(t,np.clip(d,-15*sig,15*sig),np.ones(len(t)),sig)
        extra['clip_replay']=int(abs(original['period']-p)<1.e-7 and abs(s.centered(original['epoch_btjd'],p,e))<1.e-6)
        alt=s.predict(t,d,np.ones(len(t)),sig);pn=alt['period'];en=alt['epoch_btjd']
        def offset(f):
            v=e+p*f
            return abs(s.centered(v+p*round((result['mid_btjd']-v)/p),pn,en))*24
        da,db=offset(fa),offset(fb)
        extra.update(unclip_period=pn,unclip_epoch_btjd=en,unclip_to_a_h=da,unclip_to_b_h=db,
                     unclip_b=int(abs(pn/p-1)<.01 and db<1 and db<da))
    return dict(result,**extra)
