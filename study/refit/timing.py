"""Transfer the catalogue geometry and the independently extracted velocity scale to TESS."""
from model import *

def test():
    # Orbit from the astrometric catalogue alone (TCB periods converted to TDB).
    a=np.zeros(16)
    a[:6]=[float(orb['period'])/TCB,float(orb['eccentricity']),float(orb['tperi_btjd']),float(orb['arg_periastron']),float(orb['inclination']),float(orb['pos_ascending_node'])]
    rows=read(D/'spectra/blind_velocities.csv');vs=col(rows,'v12')
    assert max(abs(rt-col(rows,'btjd')))<1.e-6
    d,v=basis(a,T)[2:];f=(rt-t0)/p0
    A=np.c_[rt*0+1,np.sin(f*2*np.pi),np.cos(f*2*np.pi),v[l:]]
    k=np.linalg.lstsq(A,vs,rcond=None)[0][-1]
    sel=col(rows,'clean')==1
    kclear=np.linalg.lstsq(A[sel],vs[sel],rcond=None)[0][-1]
    u=(tt-np.mean(tt))/365.25;YEAR=np.c_[np.sin(2*np.pi*u),np.cos(2*np.pi*u)]
    G=col(oc,'group')
    y0=np.c_[cycles*0+1,cycles/1e3]
    results=[];series=[]
    for j in [0,1]:
        t=fl==j
        tests=[('linear',y0,0),('parabola',np.c_[y0,u*u],0),('year',np.c_[y0,YEAR],0),('year_drift',np.c_[y0,YEAR,YEAR*u[:,None]],0),('catalog_free',np.c_[y0,d[m:l]],0),('blind_RV',y0,k),('clean_blind_RV',y0,kclear),('opposite',y0,-k)]
        for label,X,K in tests:
            y=yd-K*d[m:l]
            def resid(a):return y-X@np.linalg.lstsq(X[a],y[a],rcond=None)[0]
            r=resid(t);outs=[];hold={}
            for g in np.unique(G[t]):
                train=t&(G!=g);mask=t&(G==g)
                if np.linalg.matrix_rank(X[train])<X.shape[1]:continue
                h=resid(train)[mask];outs.append(rms(h))
                hold.update(zip(np.flatnonzero(mask),h))
            results.append(dict(series=j,model=label,velocity_K=K,fit_rms=rms(r[t]),withheld_rms=rms(outs) if len(outs)==4 else '',n_test_seasons=len(outs),last_rms=outs[-1] if len(outs)==4 else ''))
            if label in ['linear','year','blind_RV','clean_blind_RV']:
                for i in np.flatnonzero(t):series.append(dict(series=j,model=label,sector=oc[i]['sector'],btjd=tt[i],err_s=sd[i],OC=float(oc[i]['oc_s']),model_OC=float(oc[i]['oc_s'])-r[i],residual=r[i],held=hold.get(i,'')))
    write(D.parent/'results/independent.csv',results)
    write(D.parent/'results/pred.csv',series)
if __name__=='__main__':test()
