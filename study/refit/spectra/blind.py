"""Outer-period blind check. Only linear short ephemeris used for velocity extraction. No W(t) nor LTTE used."""
from validation import *
from differential import residual,solve,rms
def linears():
    phase=(t-P['t0_fit'])/P['p_fit']%1
    Z=-np.sin(2*np.pi*phase)
    outputs=[]
    for i in np.unique(groups):
        hold=groups==i
        d,q,l=fit(mask=~hold,fix={2:0,14:0},Z=Z)
        for j in np.flatnonzero(hold):
            outputs.append(dict(id=D['ids'][j],btjd=t[j],phase=phase[j],z=Z[j],block=groups[j],clean=int(far[j]),**velocity_trials(q,j,Z=Z)))
    save('blind_velocities.csv',outputs)
    return np.array([[d['v12'],d['v3']] for d in outputs]),Z,phase
def spectrum():
    y,Z,phase=linears()
    X=np.c_[np.ones(len(t)),Z,np.cos(2*np.pi*phase)]
    paths={'v12':y[:,0],'v3':y[:,1],'difference':y[:,0]-y[:,1]}
    f=np.linspace(1/2000,1/30,32001)
    out=[];display=[]
    for tag,use in [('all',allp),('clean',far)]:
        tt=t[use];x=X[use];g=groups[use]
        def basis(fs):
            w=2*np.pi*tt[:,None]*fs
            s=residual(x,np.sin(w));c=residual(x,np.cos(w))
            s/=np.linalg.norm(s,axis=0);c-=s*(s*c).sum(0);c/=np.linalg.norm(c,axis=0)
            return s,c
        S,C=basis(f)
        for kind,Y in paths.items():
            yy=Y[use];e=residual(x,yy);rss=e@e
            power=(e@S)**2+(e@C)**2
            j=np.argmax(power)
            d=dict(sample=tag,trace=kind,n=len(yy),period=1/f[j],rms=np.sqrt((rss-power[j])/len(yy)),rms_base=rms(e),r2=power[j]/rss)
            for key,period in [('year',365.25),('Gaia',P['period'])]:
                b=np.c_[x,np.sin(2*np.pi*tt/period),np.cos(2*np.pi*tt/period)]
                d['rms_'+key]=rms(residual(b,yy))
            # Delete one observing block and let the optimum move across the full range.
            dropped=[]
            for b in np.unique(g):
                m=g!=b
                fs=np.linspace(1/2000,1/30,8001)
                w=2*np.pi*tt[m,None]*fs
                si=residual(x[m],np.sin(w));co=residual(x[m],np.cos(w))
                si/=np.linalg.norm(si,axis=0);co-=si*(si*co).sum(0);co/=np.linalg.norm(co,axis=0)
                p=(yy[m]@si)**2+(yy[m]@co)**2
                dropped.append(1/fs[np.argmax(p)])
            d.update(drop_min=np.min(dropped),drop_max=np.max(dropped),jack_se=np.std(dropped)*np.sqrt(len(dropped)-1))
            print(tag,kind,*(round(d[k],3) for k in ('period','rms','rms_year','rms_Gaia','drop_min','drop_max','jack_se')),flush=True)
            out.append(d)
            for k in np.flatnonzero(((1/f>300)&(1/f<480)) | (np.arange(len(f))%100==0)):
                display.append(dict(sample=tag,trace=kind,period=1/f[k],rms=np.sqrt((rss-power[k])/len(yy)),partial_r2=power[k]/rss))
    save('blind_peaks.csv',out);save('blind_scan.csv',display)
if __name__=='__main__':spectrum()
