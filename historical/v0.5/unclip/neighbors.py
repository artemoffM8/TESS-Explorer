"""Look for similar signals on other strong targets already in the same sector."""
from measure import *
LEGACY=D/"base" if (D/"base/tess100k/raw").is_dir() else D.parent
from functools import lru_cache

def read_curve(r):
    i=r['batch'];tic=r['tic'];col=r['flux'];cad=r['cadence_s']
    if r['role']=='main':
        file=D/(f'ingest/batches/{i}.csv' if i else 'base/sample.csv')
        m=next(v for v in rows(file) if v['tic']==tic)
        if i:
            with (D/f'raw/{i}.bin').open('rb') as f:
                f.seek(int(m['offset']));blob=f.read(int(m['length']))
        else:blob=next((x/m['filename']).read_bytes() for x in (LEGACY/'tess100k/raw',LEGACY/'tess10k/raw') if (x/m['filename']).exists())
    else:
        if i:
            data=json.loads((D/f'extra/chunks/{i}.json').read_text())
            m=next(v[2] for v in data if v[0]['tic']==tic);directory=D/'extra/raw'
        else:
            directory,m=next((x/'raw',v) for x in (LEGACY/'tess100k/extra',LEGACY/'tess10k/extra') for v in rows(x/'manifest.csv') if v['tic']==tic)
        blob=(directory/m['filename']).read_bytes()
    assert m['sha256']==r['sha256']
    return lightcurve(blob,m,col,cad)

def correlate(t,x,v,y):
    # Compare observed flux, not phase-folded templates. Small barycentric time shifts allowed.
    j=np.searchsorted(v,t);j0=np.maximum(0,j-1);j1=np.minimum(j,len(v)-1)
    j=np.where(abs(t-v[j0])<abs(t-v[j1]),j0,j1)
    m=abs(v[j]-t)*86400<60
    if m.sum()<25 or min(np.std(x[m]),np.std(y[j[m]]))==0:return int(m.sum()),''
    return int(m.sum()),float(np.corrcoef(x[m],y[j[m]])[0,1])

def neighbors(parts,pairs,suffix):
    info={(r['tic'],r['role']):r for r in parts}
    main=[r for r in parts if r['role']=='main']
    todo=[r['tic'] for r in pairs if r['flip'] and r['phase_miss']]
    strict={r['tic']:r['strict'] for r in pairs}
    ra,dec=np.deg2rad([[r['ra'] for r in main],[r['dec'] for r in main]])
    data=[]
    @lru_cache(maxsize=64)
    def f(tic,role):
        r=info[tic,role];a=read_curve(r)
        t,y,d,sig=detrend(a,r['flux'],r['cadence_s'])
        return t,d
    for tic in todo:
        r=info[tic,'main'];a,b=np.deg2rad([r['ra'],r['dec']])
        u=np.sin((b-dec)/2)**2+np.cos(b)*np.cos(dec)*np.sin((a-ra)/2)**2
        dist=np.rad2deg(2*np.arcsin(np.sqrt(np.clip(u,0,1))))*3600
        for j in np.argsort(dist):
            if dist[j]>120:break
            x=main[j];other=x['tic']
            if tic==other or x['sector']!=r['sector'] or abs(x['period']/r['period']-1)>=.01:continue
            n,rho=correlate(*f(tic,'main'),*f(other,'main'))
            sec2='';n2='';rho2=''
            if (other,'extra') in info and info[tic,'extra']['sector']==info[other,'extra']['sector']:
                sec2=info[tic,'extra']['sector']
                n2,rho2=correlate(*f(tic,'extra'),*f(other,'extra'))
            data.append(dict(tic=tic,neighbor=other,arcsec=float(dist[j]),tmag=r['tmag'],neighbor_tmag=x['tmag'],
                             period=r['period'],neighbor_period=x['period'],neighbor_strict=strict.get(other,''),
                             sector=r['sector'],n=n,r=rho,sector2=sec2,n2=n2,r2=rho2))
    keys='tic neighbor arcsec tmag neighbor_tmag period neighbor_period neighbor_strict sector n r sector2 n2 r2'.split()
    write(U/f'neighbors_{suffix}.csv',data,keys)
    return data
