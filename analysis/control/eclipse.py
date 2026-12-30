"""Single-aperture implementation of the original TESS Explorer eclipse fit."""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import CubicSpline
from scipy.stats import binned_statistic

SEC = 86400.


def mad(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def windows(seed, j, col):
    p = float(seed["p"])
    epoch = float(seed["t0"]) + j*p*float(seed["phase2"])
    h1 = float(seed["fwhm1"])
    h = np.clip(float(seed["fwhm2"]) if j else h1, .6*h1, 1.42*h1)
    gap = p * min(float(seed["phase2"]), 1.-float(seed["phase2"]))
    W = min(.468*gap, max(.17, 1.95*h))
    data=[]
    for s,a in col.items():
        time, samples, seconds = a
        cad = seconds / SEC
        flux = samples[:, None].astype(float)
        for k in np.unique(np.rint((time-epoch)/p).astype(int)):
            pred=epoch+k*p
            x0,x1=np.searchsorted(time,[pred-W,pred+W])
            x=time[x0:x1]-pred;y=flux[x0:x1].copy()
            if len(x)<9:continue
            keep=np.isfinite(y).all(axis=1)&(y[:,0]<1.9)&(y[:,0]>.04)
            x=x[keep];y=y[keep]
            if len(x)<9 or x.min()>-.72*W or x.max()<.72*W:continue
            ext=abs(x)>.73*W
            if min(np.sum(x<-.71*W),np.sum(x>.71*W))<2:continue
            if min(np.sum((x*sign>0)&(x*sign<min(.88*W,h))) for sign in (-1,1))*cad<.48*min(.88*W,h):continue
            if (np.max(np.diff(x))>max(.39*h,1.6*cad)):continue
            base=np.median(y[ext],axis=0)
            if base[0]<=.15 or base[0]>1.8:continue
            y=y/np.maximum(base,.1)
            lo=np.median(y[x<-.71*W,0]);hi=np.median(y[x>.71*W,0])
            z=1+(hi-lo)*x/(1.7*W)-y[:,0]
            m=np.median(z[abs(x)<.31*h]) if any(abs(x)<.31*h) else 0
            data.append((s,int(k),pred,cad,x,y,z,m))
    return data,h,W
def template(d,h,W):
    fine=min(z[3] for z in d)
    items=[z for z in d if z[3]<fine*1.1 and z[7]>0]
    if len(items)<6:items=[z for z in d if z[7]>0]
    if len(items)<1:raise ValueError('no eclipse')
    x=np.abs(np.concatenate([v[4] for v in items]))
    z=np.concatenate([v[6]/v[7] for v in items])
    bins=int(np.clip(len(x)//22,36,140));edges=np.linspace(0,W,bins+1)
    prof=binned_statistic(x,z,'median',bins=edges)[0]
    grid=(edges[:-1]+edges[1:])*.5
    ok=np.isfinite(prof);prof=np.interp(grid,grid[ok],prof[ok])
    prof=gaussian_filter1d(prof,max(1.05,.014*bins*h/W),mode='reflect')
    prof-=np.median(prof[grid>.8*W]);prof/=np.mean(prof[grid<.08*h])
    grid=np.r_[-1.6*W,-1.15*W,-grid[::-1],grid,1.15*W,1.6*W]
    vals=np.r_[0,0,prof[::-1],prof,0,0]
    spl=CubicSpline(grid,vals,bc_type='clamped')
    return spl,spl.antiderivative()
def measure(x,y,cad,h,W,tpl,degree=1):
    spl,anti=tpl
    # Integration of the high-cadence template with a boxcar. Extra blurring at
    # the smallest cadence is avoided by subtracting the base exposure in quadrature.
    span=np.sqrt(max(0,cad**2-(200/SEC)**2))
    basis=np.vander(x/W,degree+1)
    def profile(d):
        v=x-d
        if span<1.e-6:return spl(v),-spl(v,1)
        return (anti(v+span/2)-anti(v-span/2))/span,(spl(v-span/2)-spl(v+span/2))/span
    def solve(d,w):
        f,df=profile(d)
        X=np.c_[basis,-f]
        b=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0];r=y-X@b
        jac=-df*b[-1];delta=jac-X@np.linalg.lstsq(X*w[:,None],jac*w,rcond=None)[0]
        return b[-1],r,delta,w*delta
    d=0.;bound=min(.34*h,.32*W)
    wt=np.ones(len(x))
    for k in range(10):
        amp,r,j,z=solve(d,wt)
        sc=max(.0001,mad(r))
        step=(r*wt@z)/max(z@z,1.e-20)
        d=np.clip(d+np.clip(step,-.14*h,.14*h),-bound,bound)
        if k>=1:wt=np.minimum(1,3.8*sc/np.maximum(abs(r),1.e-10))
        if k>2 and abs(step)<.02/SEC:break
    amp,r,j,z=solve(d,wt)
    sc=max(mad(r),np.sqrt(np.mean((r*wt)**2)),1.e-5)
    err=sc/max(np.linalg.norm(z),1.e-12)
    return d*SEC,err*SEC,amp,sc,abs(d)<.98*bound and amp>0 and amp/sc>3.5 and err<.12*h and np.mean(wt<.8)<.16

def remeasure(seed, j, frames):
    segments, h, width = windows(seed, j, frames)
    profile = template(segments, h, width)
    out = {}
    for sector, cycle, pred, cad, x, y, *_ in segments:
        shift, error, amplitude, scatter, ok = measure(x, y[:, 0], cad, h, width, profile)
        out[sector, cycle] = (float(shift), bool(ok))
    return out
