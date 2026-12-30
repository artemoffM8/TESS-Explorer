"""Cross-predict measured (continuum-filtered) line profiles. All training fits start at zero outer motion."""
from model import *
def velocity_trials(q,j,base=data0,Z=z):
    V,U,Y,valid,err,T,ix=base
    def clean(x):return x-(x@T)@T.T
    start=np.array([q[0]+q[1]*Z[j],q[12]])
    def loss(a):
        u=stellar(q,V,U,a[:1],a[1:])[0][0]
        return clean(u-Y[j])[valid[j]]
    r=least_squares(loss,start,bounds=(start-95,start+95),loss='soft_l1',f_scale=.075)
    H=np.linalg.pinv(r.jac.T@r.jac)*np.mean(r.fun*r.fun)
    return dict(v12=r.x[0],v3=r.x[1],v12_err=np.sqrt(H[0,0]),v3_err=np.sqrt(H[1,1]),rho=H[0,1]/np.sqrt(H[0,0]*H[1,1]),start12=start[0],start3=start[1])
def scenarios():
    no={2:0,14:0}
    out=[('orbit',{}),('short',dict(fix=no)),('common',dict(link=True)),('no3',dict(fix={14:0})),('no12',dict(fix={2:0})),('annual',dict(fix=no,nuis=year)),('orbit_annual',dict(nuis=year)),('bary',dict(fix=no,nuis=BC[:,None]/30)),('scan',dict(fix=no,nuis=direction)),('scan2',dict(fix=no,nuis=angle2)),('year_scan',dict(fix=no,nuis=np.c_[year,direction])),('orbit_year_scan',dict(nuis=np.c_[year,direction])),('linear',dict(fix=no,nuis=(epoch-epoch.mean())[:,None])),('orbit_inner3',dict(freeK=True)),('orbit_gamma',dict(common=False)),('harm365',dict(fix=no,nuis=np.c_[year,np.sin(4*np.pi*epoch),np.cos(4*np.pi*epoch)]))]
    return out
def cross():
    summary=[];points=[];vels=[]
    annual=np.floor(epoch).astype(int)
    # Hold out repeated scan families modulo 180 degrees irrespective of year.
    sectors=np.floor(np.nan_to_num(angle%np.pi,nan=-.2)/np.pi*6).astype(int)
    for tag,m,g in [('block',allp,groups),('year',allp,annual),('scan',allp,sectors),('clean_block',far,groups),('clean_year',far,annual)]:
        cmp=[]
        for test,kw in scenarios():
            if tag not in ('block','year') and test not in ('orbit','short','common','no3','annual','orbit_annual','scan','bary','harm365'):continue
            groups_here=np.unique(g[m]);cv=[];failed=0
            for i in groups_here:
                hold=m&(g==i)
                d,q,L=fit(mask=m&~hold,**kw)
                failed+=1-d['converged']
                cv.append(L[hold].sum())
                points.append(dict(sample=tag,test=test,held_block=i,n_hold=hold.sum(),holdout_cost=cv[-1],**d))
                if test=='short' and tag=='block':
                    for j in np.flatnonzero(hold):
                        vels.append(dict(id=D['ids'][j],btjd=t[j],phase=phase[j],z=z[j],w=W[j],block=groups[j],annual=annual[j],sector=sectors[j],angle_deg=np.rad2deg(angle[j]),along_as=al[j],across_as=ac[j],blend=D['flags'][j],clean=int(far[j]),bc=BC[j],snr=D['expected_sig_to_noise'][j],rv_single=D['radial_velocity'][j],**velocity_trials(q,j)))
            cv=np.asarray(cv)
            if test=='orbit':ref=cv.copy()
            delta=cv-ref
            stats=dict(sample=tag,test=test,n=m.sum(),blocks=len(cv),fail=failed,cost=cv.sum(),delta=delta.sum(),delta_block_se=delta.std(ddof=1)*np.sqrt(len(delta)),fraction_pct=100*delta.sum()/cv.sum(),orbit_wins=np.sum(delta>0))
            summary.append(stats)
            if test in ('short','common','no3','annual','orbit_annual','scan','bary','harm365'):print(tag,test,*(round(stats[k],4) for k in ('delta','delta_block_se','orbit_wins','blocks','fail')),flush=True)
            save('performance.csv',summary)
            if vels:save('velocities.csv',vels)
        save('predictions.csv',points)
