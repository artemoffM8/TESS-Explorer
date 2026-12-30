"""Empirical localization of the variable component of TESScut pixel files.
Run queue_pixels.py, getpixels.py first. Results are screening diagnostics.
"""
from search import *
import json,zipfile
from io import BytesIO
from scipy.optimize import least_squares
from scipy.ndimage import uniform_filter1d
from astropy.wcs import WCS
from getpixels import path,url
P=HERE/'pixels'/'registered'
yy,xx=np.indices((9,9))
edge=(xx==0)|(xx==8)|(yy==0)|(yy==8)

def gauss(im,loc,seed=None):
    tx,ty=loc
    roi=np.hypot(xx-tx,yy-ty)<3.35
    if seed is None:
        iy,ix=np.unravel_index(np.argmax(np.where(roi,im,-np.inf)),im.shape)
    else:ix,iy=seed[:2]
    region=np.hypot(xx-ix,yy-iy)<2.85
    X=xx[region];Y=yy[region];Z=im[region]
    scale=np.max(np.abs(Z))+1e-10
    Z=Z/scale
    def err(z):
        u,v,w,a,c=z
        return a*np.exp(-((X-u)**2+(Y-v)**2)/(2*w**2))+c-Z
    def jac(z):
        u,v,w,a,c=z
        g=np.exp(-((X-u)**2+(Y-v)**2)/(2*w**2))
        return np.column_stack((a*g*(X-u)/w**2,a*g*(Y-v)/w**2,a*g*((X-u)**2+(Y-v)**2)/w**3,g,np.ones_like(g)))
    fit=least_squares(err,[ix,iy,.76,max(Z.max()-np.median(Z),.01),np.median(Z)],jac=jac,
                      bounds=([ix-1.6,iy-1.6,.38,0,-np.inf],[ix+1.6,iy+1.6,1.58,np.inf,np.inf]),max_nfev=32,ftol=1e-6)
    u,v,w,a,c=fit.x
    return np.array([u,v,w,a*scale,c*scale,np.sqrt(np.mean(fit.fun**2))/max(a,1e-8)])

def data(row):
    f=path(row)
    with zipfile.ZipFile(f) as z:
        with fits.open(BytesIO(z.read(next(n for n in z.namelist() if n.endswith('fits'))))) as h:
            assert h[0].header['SECTOR']==int(row['sector'])
            wcs=WCS(h[2].header)
            pos=wcs.all_world2pix([[float(row['ra']),float(row['dec'])]],0)[0]
            assert np.linalg.norm(pos-4)<2
            qf=HERE/row['qlp']
            assert qf.resolve().is_relative_to(HERE)
            with qf.open('rb') as stream:
                stream.seek(int(row.get('offset',0)))
                blob=stream.read(int(row.get('length',-1)))
            assert hashlib.sha256(blob).hexdigest()==row['sha256']
            with fits.open(BytesIO(blob),memmap=False) as qh:
                q=qh[1].data
                assert int(qh[0].header['TICID'])==int(row['tic']) and int(qh[0].header['SECTOR'])==int(row['sector'])
            d=h[1].data
            idx=np.searchsorted(q['TIME'],d['TIME'])
            idx=np.clip(idx,1,len(q)-1)
            idx-=(abs(d['TIME']-q['TIME'][idx-1])<abs(d['TIME']-q['TIME'][idx])).astype(int)
            original=idx.copy()
            ts=d['TIME'].astype(float)-d['TIMECORR'].astype(float)
            # Map exposures via elapsed spacecraft time and QLP cadence numbers.
            # Ignore sectors where relative indices cannot be aligned uniquely.
            step=float(h[1].header.get('TIMEDEL',np.nan))
            if not (0<step<.05):step=round(np.nanmedian(np.diff(ts))*86400)/86400
            step=round(step*86400)/86400
            clock=(ts-ts[0])/step
            qcad=q['CADENCENO'].astype('int64')-int(q['CADENCENO'][0])
            assert np.max(abs(clock-np.rint(clock)))<.1
            qid=np.rint(clock).astype('int64')
            # In S3 the QLP series can start 16 exposures before TESScut.
            expected=int(np.rint((d['TIME'][0]-q['TIME'][0])/step))
            scores=[(np.isin(qcad,qid+shift).sum(),-abs(shift-expected),shift) for shift in range(expected-4,expected+5)]
            score,_,shift=max(scores)
            assert score>=min(len(q),len(d))*.995,(row['tic'],score,len(q),len(d),shift)
            idx=np.minimum(len(q)-1,np.searchsorted(qcad,qid+shift))
            matched=qcad[idx]==qid+shift
            delta=abs(q['TIME'][idx]-d['TIME'])
            assert np.nanmedian(delta[matched])<2*step
            if step>.015:assert np.max(delta[matched])<.25*step
            diagnostic=dict(matched=int(matched.sum()),shift=int(shift),nearest_different=int((matched&(idx!=original)).sum()),delta_sec=float(np.max(delta[matched])*86400))
            flux='SYS_RM_FLUX' if row['mode']=='slow' else 'DET_FLUX'
            if flux not in q.names:flux='KSPSAP_FLUX'
            cadence=np.nanmedian(np.diff(q['TIME']))
            ok=(d['QUALITY']==0)&(q['QUALITY'][idx]==0)&matched
            ok&=np.all(np.isfinite(d['FLUX']),axis=(1,2))&np.isfinite(q[flux][idx])
            t=q['TIME'][idx[ok]].astype(float)
            assert len(t)>100 and np.all(np.diff(t)>0)
            cube=d['FLUX'][ok].astype(float)
            y=q[flux][idx[ok]].astype(float)
            y=(y/np.median(y)-1)*1000
    return t,cube,y,pos,wcs,cadence,diagnostic
def profile(t,y,p,zero,n=96):
    nb=np.floor(((t-zero)/p+.5)%1*n).astype(int)%n
    vals=[np.median(y[nb==i]) if (nb==i).any() else np.nan for i in range(n)]
    return [float(round(x,5)) if np.isfinite(x) else None for x in vals]
def waves(cube,t,y,p,cadence):
    # Fit the phase from the QLP series alone. Apply the same linear high-pass
    # to the phase template and to all 81 pixels, breaking at gaps.
    b=np.column_stack([np.cos(2*np.pi*t/p),np.sin(2*np.pi*t/p),np.ones(len(t))])
    co=np.linalg.lstsq(b,np.clip(y,-8*robust(y),8*robust(y)),rcond=None)[0]
    zero=(np.arctan2(co[1],co[0])/(2*np.pi)+.5)*p
    zero=zero+round((np.mean(t)-zero)/p)*p
    wr=-np.cos(2*np.pi*(t-zero)/p)
    r=np.empty_like(cube);c=np.empty_like(wr)
    window=max(5,int(min(.96*p,2.4)/cadence)//2*2+1)
    for it in np.split(np.arange(len(t)),np.where(np.diff(t)>max(.03,4*cadence))[0]+1):
        a,b=it[0],it[-1]+1
        r[a:b]=cube[a:b]-uniform_filter1d(cube[a:b],window,axis=0,mode='reflect')
        c[a:b]=wr[a:b]-uniform_filter1d(wr[a:b],window,mode='reflect')
    med=np.median(r,axis=0);sig=1.4826*np.median(abs(r-med),axis=0)
    r=np.clip(r-med,-8*sig,8*sig)
    j=np.floor((t-t[0])/max(p,1)).astype(int)
    i=np.unique(j,return_index=True)[1]
    nums=np.add.reduceat(c[:,None,None]*r,i,axis=0)
    den=np.add.reduceat(c*c,i)
    good=den>max(5,np.median(den)*.1)
    alt=r[wr>.8].mean(axis=0)-r[wr<-.8].mean(axis=0)
    return nums[good],den[good],alt,zero,len(t),[]
def boxes(cube,t,y,p,row):
    zero=float(row['epoch']);dur=float(row['duration_h'])/24
    j=np.rint((t-zero)/p).astype(int)
    u=(t-zero-j*p)/dur
    nums=[];dep=[];alt=[];used=0
    for i in np.unique(j):
        a=(j==i)&(abs(u)<.5)
        l=(j==i)&(u<-.75)&(u>-1.6)
        r=(j==i)&(u>.75)&(u<1.6)
        if min(a.sum(),l.sum(),r.sum())<(2 if np.median(np.diff(t))>.015 else 4):continue
        w=(np.median(u[a])-np.median(u[l]))/(np.median(u[r])-np.median(u[l]))
        def diff(z):return (1-w)*np.median(z[l],axis=0)+w*np.median(z[r],axis=0)-np.median(z[a],axis=0)
        nums.append(diff(cube));dep.append(round(float(diff(y)),5))
        alt.append(.5*(np.mean(cube[l],axis=0)+np.mean(cube[r],axis=0))-np.mean(cube[a],axis=0))
        used+=int((a|l|r).sum())
    if not nums:raise ValueError('No fully bracketed events')
    nums=np.asarray(nums)
    if len(nums)>=5:
        center=np.median(nums,axis=0)
        lim=4*1.4826*np.median(abs(nums-center),axis=0)
        nums=np.clip(nums,center-lim,center+lim)
    return nums,np.ones(len(nums)),np.median(alt,axis=0),zero,used,dep

def measure(row,nboot=160):
    t,cube,y,pos,wcs,cad,diagnostic=data(row);p=float(row['period'])
    field=np.median(cube,axis=0)
    cube-=np.median(cube[:,edge],axis=1)[:,None,None]
    if row['mode'] in ('box','secondary'):nums,den,alt,zero,used,deps=boxes(cube,t,y,p,row)
    else:nums,den,alt,zero,used,deps=waves(cube,t,y,p,cad)
    n=len(den)
    im=nums.sum(axis=0)/den.sum()
    fit=gauss(im,pos)
    x,y0,w,a,b,res=fit
    altfit=gauss(alt,pos)
    d=np.linalg.norm(pos-fit[:2])
    sep=np.linalg.norm(altfit[:2]-fit[:2])
    source=wcs.all_pix2world([fit[:2]],0)[0]
    rng=np.random.default_rng([810040,int(row['tic']),int(row['sector'])])
    ids=rng.integers(n,size=(nboot,n))
    images=nums[ids].sum(axis=1)/den[ids].sum(axis=1)[:,None,None]
    # Re-acquire the dominant peak in each bootstrap to reveal competing sources.
    bs=np.asarray([gauss(z,pos)[:2] for z in images])
    ci=np.percentile(np.linalg.norm(bs-pos,axis=1),[2.5,97.5])
    spread=np.percentile(np.linalg.norm(bs-fit[:2],axis=1),95)
    mask=np.exp(-((xx-x)**2+(yy-y0)**2)/(2*w*w))
    mask-=mask.mean()
    amp=np.sum(im*mask)
    noise=np.std(np.sum(images*mask,axis=(1,2)),ddof=1)
    quality=amp/max(noise,1e-8)
    half=[]
    for block in np.array_split(np.arange(n),2):
        if len(block):half.append(gauss(nums[block].sum(axis=0)/den[block].sum(),pos)[:2])
    split=np.linalg.norm(half[0]-half[-1])
    warn=[]
    if n<4:warn.append('few')
    if quality<5 or amp<=0:warn.append('weak')
    if spread>.5 or split>.65 or sep>.6:warn.append('drift')
    if w<.42 or w>1.5 or res>.24:warn.append('shape')
    if min(x,y0,8-x,8-y0)<1.1:warn.append('edge')
    if warn:status='uncertain'
    elif d<=.35 and ci[1]<.55:status='near'
    elif d>.6 and ci[0]>.4:status='offset'
    else:status='border'
    record=dict(tic=row['tic'],sector=row['sector'],mode=row['mode'],period=p,reason=row['reason'],status=status,warnings='|'.join(warn),
            frames=len(t),used=used,blocks=n,tic_x=pos[0],tic_y=pos[1],x=x,y=y0,offset_px=d,lo=ci[0],hi=ci[1],spread=spread,half_delta=split,alt_delta=sep,
            width=w,rel_resid=res,amp_to_scatter=quality,signal_ra=source[0],signal_dec=source[1],zero=zero,url=url(row),
            cut_sha256=hashlib.sha256(path(row).read_bytes()).hexdigest())
    record={k:round(float(v),9) if isinstance(v,(float,np.floating)) else v for k,v in record.items()}
    return dict(result=record,cadence=diagnostic,field=field.round(3).tolist(),signal=im.round(5).tolist(),alternative=alt.round(5).tolist(),fold=profile(t,y,p,zero,160),events=deps)
def key(r):
    return "{sector}-{tic}-{mode}".format(**r)
def analyze(r):
    d=measure(r)
    out=P/'maps'/(key(r)+'.json')
    out.with_suffix('.tmp').write_text(json.dumps(d,allow_nan=False))
    out.with_suffix('.tmp').replace(out)
    z=d['result']
    return key(r),z['status'],round(z['offset_px'],3),round(z['amp_to_scatter'],1),z['warnings']
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--resume',action='store_true')
    parser.add_argument('--available',action='store_true')
    parser.add_argument('--jobs',type=int,default=4)
    args=parser.parse_args()
    (P/'maps').mkdir(exist_ok=True)
    queue=readcsv(P/'queue.csv')
    if args.available:queue=[r for r in queue if path(r).exists()]
    todo=[r for r in queue if not(args.resume and (P/'maps'/(key(r)+'.json')).exists())]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for i in pool.map(analyze,todo):print(*i,flush=True)
    results=[json.loads((P/'maps'/(key(z)+'.json')).read_text())['result'] for z in queue]
    writecsv(P/'locations.csv',results)
    print(len(results),'maps')
if __name__=='__main__':main()
