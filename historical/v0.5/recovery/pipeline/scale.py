"""TESS QLP S1-13. Fixed pilot BLS and one broad Lomb-Scargle scan per star."""
from search import *
import periods as ls,sys,json
from io import BytesIO
from scipy.ndimage import uniform_filter1d
ls.HI=23.95
cut=json.loads((HERE/'pilot_thresholds.json').read_text())['methods']['clean']['cut']
C=HERE/'chunks'
def bls(a,col):
    t,y=a['TIME'],a[col]
    mask=np.isfinite(t)&np.isfinite(y)&((a['QUALITY']&24319)==0)
    t=t[mask];y=y[mask]/np.median(y[mask])-1
    assert np.all(np.diff(t)>0)
    d=y.copy()
    for r in np.split(np.arange(len(t)),np.flatnonzero(np.diff(t)>.10)+1):
        d[r]-=median_filter(y[r],size=min(37,(len(r)//2)*2+1),mode='reflect')
    sig=robust(d);clipped=np.clip(d,-15*sig,15*sig)
    w=np.ones(len(t));b=predict(t,clipped,w,sig)
    p,e,h=b['period'],b['epoch_btjd'],b['duration_h']/24
    hits=events(t,clipped,w,p,e,h)
    dep=np.asarray([u[2] for u in hits])*1e6
    b.update(passed=int(b['score']>=cut and b['dips']>=2),n_repeated=int(sum(dep>.35*b['depth_ppm'])))
    if col!='SAP_FLUX':
        b.update(strong=int(b['passed'] and b['snr']>=9 and b['n_repeated']>=3))
        d1,d2,secph,ns=0.,0.,0.,0
        if b['passed']:
            ph=((t-e)/p)%1
            r=np.abs(ph-.5)>.5-.32*h/p
            if r.any():d1=-np.median(d[r])*1e3
            width=min(.115,h/p)
            n=max(48,int(5/width))
            k=np.floor(ph*n).astype(int)%n
            den=uniform_filter1d(np.bincount(k,minlength=n).astype(float),5,mode='wrap')
            score=-uniform_filter1d(np.bincount(k,weights=clipped,minlength=n),5,mode='wrap')/np.maximum(np.sqrt(den),1e-8)
            grid=(np.arange(n)+.5)/n
            score[abs(grid-.5)>.5-max(1.7*width,.09)]=-np.inf
            ss=int(np.argmax(score));secph=grid[ss]
            z=events(t,d,w,p,e+p*secph,h)
            if z:
                d2=np.median([i[2] for i in z])*1e3
                ns=sum(i[2]>max(0,d2*.00035) for i in z)
        b.update(depth1_ppt=d1,secondary_ppt=d2,sec_phase=secph,sec_events=ns)
    return b
def wave(a):
    t,y=a['TIME'],a['KSPSAP_FLUX']
    ok=np.isfinite(t)&np.isfinite(y)&(a['QUALITY']==0)
    clean=ok.sum();ok[ok]=ls.robust(y[ok])
    t=t[ok];mid=(min(t)+max(t))*.5;t=t-mid
    y=(y[ok]/np.median(y[ok])-1)*1000;z=ls.residual(t,y)
    i,j=t<0,t>=0
    f=ls.peak(t,z);p,amp,ph=ls.fit(t,z,f)
    if min(i.sum(),j.sum())<3:
        # A linear trend exhausts the degrees of freedom in a two-point half.
        return dict(n_clean=clean,n_used=len(t),period=1/f,r2=p,amp_ppt=amp,phase_max=ph,mid_btjd=mid,phase_drift='',first='',last='',
            forecast_r2='',stable=0,aux_pass=0,sap_r2='',sap_amp='',sap_diff='',bg_r2='',x_r2='',y_r2='')
    f1=ls.peak(t[i],z[i]);f2=ls.peak(t[j],z[j])
    r1,a1,h1=ls.fit(t[i],z[i],f);r2,a2,h2=ls.fit(t[j],z[j],f)
    _,b,epoch=ls.fit(t[i],z[i],f1)
    pred=ls.residual(t[j],b*np.cos(ls.TAU*(f1*t[j]-epoch)))
    forecast=1-np.sum((z[j]-pred)**2)/np.sum(z[j]**2)
    span=np.ptp(t)
    drift=ls.diff_phase(h1,h2)
    stable=p>=.1 and min(r1,r2)>=.05 and min(a1,a2)/max(a1,a2)>=.5 and drift<=.1 and max(abs(f1-f),abs(f2-f))*span<=1 and forecast>0 and f*span>=5
    sapr,sapa,sapp=ls.check_column(t,a['SAP_FLUX'][ok],f,True)
    bg,x,y=[ls.check_column(t,a[k][ok],f)[0] for k in ('SAP_BKG','SAP_X','SAP_Y')]
    aux=stable and .5<=sapa/amp<=2 and ls.diff_phase(sapp,ph)<=.10 and np.max([bg,x,y])<.05 and min(f-.2,23.95-f)*span>.5
    return dict(n_clean=clean,n_used=len(t),period=1/f,r2=p,amp_ppt=amp,phase_max=ph,mid_btjd=mid,phase_drift=drift,first=1/f1,last=1/f2,
        forecast_r2=forecast,stable=int(stable),aux_pass=int(aux),sap_r2=sapr,sap_amp=sapa,sap_diff=ls.diff_phase(sapp,ph),bg_r2=bg,x_r2=x,y_r2=y)
def run(row,file=None):
    f=RAW/row['filename'] if file is None else file
    blob=f.read_bytes();assert hashlib.sha256(blob).hexdigest()==row['sha256']
    with fits.open(BytesIO(blob),memmap=False) as h:
        m=h[0].header
        assert int(m['TICID'])==int(row['tic']) and int(m['SECTOR'])==int(row['sector'])
        assert abs(h[1].header['TIMEDEL']*86400-1800)<1
        d=h[1].data
        a={k:d[k].astype(float if k!='QUALITY' else np.int64) for k in ('TIME','KSPSAP_FLUX','QUALITY','SAP_FLUX','SAP_BKG','SAP_X','SAP_Y')}
    q=bls(a,'KSPSAP_FLUX');b=bls(a,'SAP_FLUX');z=wave(a)
    out=dict(tic=row['tic'],sector=row['sector'],teff=m.get('TEFF',''),radius=m.get('RADIUS',''),**q)
    out.update(sap_period=b['period'],sap_score=b['score'],sap_depth_ppm=b['depth_ppm'],sap_pass=b['passed'],sap_agree=int(abs(b['period']/q['period']-1)<.01))
    out.update({'ls_'+k:v for k,v in z.items()})
    return {k:(f'{v:.11g}' if np.isfinite(v) else '') if isinstance(v,(float,np.floating)) else v for k,v in out.items()}
def small(rows):
    out=[]
    for r in rows:
        try:out.append(run(r))
        except Exception as e:
            print('ERROR',r['tic'],repr(e),flush=True);raise
    return out
def process(jobs):
    C.mkdir(exist_ok=True)
    file=HERE/'sample.csv';master=readcsv(file) if file.exists() else None
    t=time.time();done=0
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for start in range(10000,100000,500):
            batch=HERE/f'ingest/batches/{start:06}.csv'
            dest=C/f'{start:06}.csv'
            if master is None:
                while not batch.exists():time.sleep(2)
                rows=readcsv(batch)
            else:rows=master[start:start+500]
            assert len(rows)==500
            if dest.exists():
                assert [z['tic'] for z in readcsv(dest)]==[z['tic'] for z in rows]
                continue
            data=[x for seq in pool.map(small,[rows[i:i+10] for i in range(0,500,10)]) for x in seq]
            assert len(data)==500
            writecsv(dest.with_suffix('.tmp'),data);dest.with_suffix('.tmp').replace(dest)
            done+=500
            print(start+500,round(time.time()-t,1),round(done/(time.time()-t),2),sum(z['strong'] for z in data),flush=True)
if __name__=='__main__':process(int(sys.argv[1]) if len(sys.argv)>1 else 8)
