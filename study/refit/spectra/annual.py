"""Block sign randomization after fitting a strict year; maximum improvement searched across 30 to 2000 days."""
from differential import *
def scan():
    records=read('blind_velocities.csv')
    y0=np.array([float(r['v12'])-float(r['v3']) for r in records])
    phase=np.array([float(r['phase']) for r in records])
    results=[]
    for tag,use in [('all',allp),('clean',far)]:
        tt=t[use];yy=y0[use];g=groups[use]
        X=np.c_[np.ones(len(t)),np.sin(2*np.pi*phase),np.cos(2*np.pi*phase)][use]
        Y=np.c_[year[use]]
        fs=np.unique(np.r_[np.linspace(1/2000,1/30,3201),1/365.25,1/P['period']])
        w=2*np.pi*tt[:,None]*fs
        si=residual(X,np.sin(w));co=residual(X,np.cos(w))
        si/=np.linalg.norm(si,axis=0);co-=si*(si*co).sum(0);co/=np.linalg.norm(co,axis=0)
        jy=np.argmin(abs(fs-1/365.25))
        def score(y):
            power=(y@si)**2+(y@co)**2
            return np.max(power,axis=-1)-power[...,jy]
        obs=score(yy)
        x=np.c_[X,Y];mu=x@solve(x,yy);groups_unique=np.unique(g)
        for hc in ['ordinary','leaveout']:
            eps=yy-mu
            if hc=='leaveout':
                for i in groups_unique:
                    h=g==i;eps[h]=yy[h]-x[h]@solve(x[~h],yy[~h])
            rng=np.random.default_rng(311699919)
            successes=0;trials=20000
            index=np.searchsorted(groups_unique,g)
            for _ in range(trials//500):
                e=(1-2*rng.integers(0,2,size=(500,len(groups_unique)),dtype='int8'))[:,index]
                successes+=np.count_nonzero(score(mu+e*eps)>=obs*(1-1.e-10))
            out=dict(sample=tag,residual=hc,n=len(tt),blocks=len(groups_unique),delta_ss=obs,hits=successes,trials=trials,conditional=(successes+1)/(trials+1))
            print(out,flush=True);results.append(out)
    save('annual_null.csv',results)
if __name__=='__main__':scan()
