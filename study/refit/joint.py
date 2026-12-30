"""Direct fit to AL positions, spectral pixels and sector clocks, with a single barycentric gamma."""
from model import *
import spectra.model as sp
from scipy.optimize._numdiff import approx_derivative
assert max(abs(sp.t-rt))<1.e-6
V,U,Y,valid,err,tr,ix=sp.data0
def flatten(f):return f-(f@tr)@tr.T
obs=flatten(Y)
q0=sp.fit()[1];qlo,qhi=sp.init()[1:]
active=[*range(3,12),*range(15,24)]
xinit=np.r_[initial,q0[active]]
xinit[8:13]=[20.,23.,86.7,12.,12.]
low=np.r_[lower,qlo[active]];high=np.r_[upper,qhi[active]]
def model(p,sign=0,mode='base'):
    # Evaluate a common 3D orbit at the times actually observed by each instrument.
    u,v,d,f=basis(p,T)
    P,e,_,_,i,_,px,a0,A,B,K1,g1,g2,ep,dp,sh=p
    a12=A*P*DAY*np.sqrt(1-e**2)/(2*np.pi*np.sin(np.deg2rad(i))*AU)
    app=a0+(a0-sign*a12*px)*fluxchange if sign else a0
    y=gy-par*px-(east*u[:m]+north*v[:m])*app
    yt=yd-(ep+dp*cycles+fl*sh+A*d[m:l])
    inner=-np.sin(2*np.pi*((rt-t0)-(ep+d[l:]*A)/DAY)/(p0+dp/DAY))
    r1=g1+K1*inner+A*f[l:]
    r2=(g2 if mode=='split' else g1)-B*f[l:]
    return np.r_[y,yt,r1,r2]
def config(mode):
    ug=nss.copy();ur=sp.allp.copy();ut=fl>=0
    if mode in ['clean','clean_rv']:ur&=sp.far
    if mode in ['clean','clean_al']:ug&=ga_clear
    if mode=='primary':ut&=fl==0
    if mode=='dropG':ug&=abs(fluxchange)<.015
    if mode=='extra':ug[:]=True
    if mode=='before':ut&=col(oc,'group')<4
    if mode=='late':ut&=col(oc,'group')>1
    return ug,ut,ur
def direct(sign=0,mode='base',start=xinit,fix=None,rvscale=.041,verbose=False):
    ug,ut,ur=config(mode);a=start.copy()
    active0=np.ones(a.size,dtype=bool);active0[12]=mode=='split'
    # A masked line has no derivative. Freeze its amplitude to omit the null columns.
    for j,k in enumerate(active):
        i=k%12
        if i in (4,5,6,8,9,10,11) and not valid[:,i%4].any():active0[16+j]=False
    if mode=='primary':active0[15]=False
    if fix:
        for k,b in fix.items():active0[keys.index(k)]=False;a[keys.index(k)]=b
    mask=valid[ur];wt=ug/gs
    pg=proj@np.linalg.pinv(proj*wt[:,None])
    modep=mode if mode=='split' else ''
    def forward(w):return model(w,sign,modep)
    def eval_(z):
        b=a.copy();b[active0]=z
        f=forward(b[:16])
        x,yy,rv1,rv2=np.split(f,[m,l,l+len(rt)])
        gares=x-pg@(wt*x)
        q=q0.copy();q[active]=b[16:]
        pred,rad=sp.stellar(q,V,U,rv1[ur],rv2[ur],jac=True)
        rs=flatten(pred)-obs[ur]
        scale=np.hypot(1.,rs/.075)
        # Exact square-root residual of the soft-L1 cost.
        lam=np.sqrt(2/(1+scale))
        res=np.r_[gares*wt,yy*ut/sd,(rs*lam)[mask]/rvscale]
        J=approx_derivative(forward,b[:16],method='3-point')
        dG,dT,d1,d2=np.split(J,[m,l,l+len(rt)])
        dG=(dG-pg@(wt[:,None]*dG))*wt[:,None];dT*= (ut/sd)[:,None]
        shape=np.array([rad[k//12][k%12] for k in active])
        dv1=flatten(rad[0][0])[...,None]*d1[ur,None,None,:]
        dv2=flatten(rad[1][0])[...,None]*d2[ur,None,None,:]
        ds=np.concatenate([(dv1+dv2)[mask],np.moveaxis(flatten(shape),0,-1)[mask]],axis=1)
        ds*=(1./scale/lam)[mask,None]/rvscale
        jac=np.vstack((np.pad(np.vstack((dG,dT)),((0,0),(0,len(active)))),ds))
        return res,jac[:,active0],b,gares,yy,rv1,rv2
    table={}
    def cache(z):
        k=z.tobytes()
        if k not in table:table.clear();table[k]=eval_(z)
        return table[k]
    r=least_squares(lambda z:cache(z)[0],a[active0],jac=lambda z:cache(z)[1],bounds=(low[active0],high[active0]),x_scale='jac',max_nfev=60,ftol=3e-10)
    res,jac,b,gares,yt,vel1,vel2=cache(r.x)
    if mode!='split':b[12]=b[11]
    p=b[:16]
    # The spectrum pixels are correlated. Combine the scores of every epoch in each block.
    # Join AL+RVS within 2 days, and both TESS minima in the same sector.
    tg=np.r_[gt,rt];order=np.argsort(tg)
    blocks=np.empty(len(tg),int);blocks[order]=np.r_[0,np.cumsum(np.diff(tg[order])>2)]
    grp=np.r_[blocks[:m],1000+col(oc,'sector'),np.broadcast_to(blocks[m:][ur,None,None],mask.shape)[mask]]
    nsys=jac.shape[1];large=np.zeros((int(grp.max())+1,nsys))
    score=jac*res[:,None]
    for j in range(nsys):large[:,j]=np.bincount(grp.astype(int),weights=score[:,j],minlength=len(large))
    h=np.linalg.pinv(jac.T@jac)
    c=np.zeros((len(a),len(a)));c[np.ix_(active0,active0)]=h
    cb=c.copy();cb[np.ix_(active0,active0)]=h@large.T@large@h
    diag=dict(mode=mode,sign=sign,rvscale=rvscale,forced=str(fix or ''),success=r.success,nfev=r.nfev,al=ug.sum(),spectra=ur.sum(),times=ut.sum(),Q=2*r.cost,Q_AL=res[:m]@res[:m],Q_T=res[m:l]@res[m:l],Q_RV=res[l:]@res[l:],AL_RMS=rms(gares[ug]),t1_RMS=rms(yt[fl==0]),t2_RMS=rms(yt[fl==1]),**stellar(p,sign or -1))
    if verbose:print(mode,sign,fix,*(round(diag[k],3) for k in ['Q','Q_AL','Q_T','period','e','K12','K3','M1','M2','M3','beta','t1_RMS']),flush=True)
    return diag,b,c,cb,(gares,yt,vel1,vel2)
