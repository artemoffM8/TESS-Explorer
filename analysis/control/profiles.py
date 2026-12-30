"""RVS two-profile model adapted from TESS Explorer study/refit/spectra.
The fixed long-velocity terms are zero in all training fits in this experiment."""
import numpy as np
from scipy.optimize import least_squares
C=299792.458
ca=np.array([850.035,854.444,866.452,860.075])
h=np.array([850.482,854.773,866.740,860.075])
# center-on-pixel offsets from the nearest RVS sample for each rest wavelength.

def inputs(D,wavelength,width=48,deg=1):
    pix=np.argmin(abs(ca[:,None]-wavelength),axis=1)
    ix=pix[:,None]+np.arange(-width,width+1)
    x=wavelength[ix]
    vca=(x/ca[:,None]-1)*C;vh=(x/h[:,None]-1)*C
    y=1-D['flux'][:,ix].astype(float);err=D['flux_error'][:,ix].astype(float)
    valid=np.isfinite(y+err)&(err>0)
    y=np.where(valid,np.clip(y,-.6,.9),0.)
    T=np.linalg.qr(np.vander(np.linspace(-1,1,x.shape[1]),N=deg+1))[0]
    return vca,vh,y,valid,err,T,ix

def unpack(q,row=0):return q[row*12:(row+1)*12]
def template(q,j,z0,wh,rv,drift):
    a=unpack(q,j);return a[0]+a[1]*z0+a[2]*wh+drift+rv
def gprofile(arg,eta):
    a=(1-eta)*np.exp(-.5*arg**2);b=eta/(1+.72*arg**2)
    return a+b,arg*(a+1.44*b/(1+.72*arg**2))
def stellar(q,V,U,v1,v2,eta=0,jac=False):
    model=0.;deriv=[]
    for j,vel in enumerate([v1,v2]):
        a=unpack(q,j)
        ca_=np.r_[a[4:7],0.]
        r=(V-vel[:,None,None])/a[3];s=(U-vel[:,None,None])/a[7]
        FC,DC=gprofile(r,eta);FH,DH=gprofile(s,eta)
        model=model+FC*ca_[None,:,None]+FH*a[None,8:12,None]
        if jac:
            dc=DC*ca_[None,:,None]/a[3];dh=DH*a[None,8:12,None]/a[7]
            deriv.append([dc+dh,None,None,r*dc,*[FC*np.eye(4)[i][None,:,None] for i in range(3)],s*dh,*[FH*np.eye(4)[i][None,:,None] for i in range(4)]])
    return model,deriv
def init():
    q=np.array([11.,86.,0.,31.,.095,.13,.115,140,.012,.02,.045,.04,11.,0.,0.,107.,.09,.12,.105,140,.018,.024,.02,.04])
    lb=np.array([-80.,-160,-85,11,0,0,0,55,0,0,0,0]*2)
    ub=np.array([110.,190,85,200,.55,.55,.55,310,.4,.4,.4,.4]*2)
    return q,lb,ub
def fit(mask,base,Z,orb,allp,common=True,freeK=False,fix=None,nuis=None,link=False,rvs=None,exclude=(),eta=0,weights=False,extra=None,start=None,maxiter=55,spare=False):
    V,U,Y,valid,err,T,ix=base;valid=valid.copy()
    if exclude:valid[:,list(exclude)]=False
    q0,lb,ub=init()
    fixed={} if freeK else {13:0.}
    if fix:fixed.update(fix)
    links={12:0} if common else {}
    if link:links[14]=2
    nuisance=nuis is not None
    if nuisance:
        m=nuis.shape[1];q0=np.r_[q0,np.zeros(2*m)];lb=np.r_[lb,np.full(2*m,-75.)];ub=np.r_[ub,np.full(2*m,75.)]
    if start is not None:q0[:len(start)]=start
    for i,k in fixed.items():q0[i]=k
    active=np.array([i not in {*fixed,*links} for i in range(len(q0))])
    def fill(a):
        q=q0.copy();q[active]=a
        for i,k in links.items():q[i]=q[k]
        return q
    def clean(x):return x-(x@T)@T.T
    wt= .04/np.clip(err,.023,.12) if weights else np.ones_like(Y)
    wt=np.where(valid,wt,0.)
    if rvs is not None:Y=rvs
    if extra is not None:Y=Y-extra
    target=clean(Y)
    def predict(q,sel,jac=False):
        X=Z[sel];O=orb[sel]
        vs=[]
        for j in [0,1]:
            bias=nuis[sel]@q[24+j*m:24+(j+1)*m] if nuisance else 0
            vs.append(template(q,j,X,O,0,bias))
        y,J=stellar(q,V,U,*vs,eta=eta,jac=jac)
        if jac:
            for j in range(2):
                J[j][1]=J[j][0]*X[:,None,None];J[j][2]=J[j][0]*O[:,None,None]
            jj=J[0]+J[1]
            if nuisance:jj.extend(J[j][0]*nuis[sel,k,None,None] for j in [0,1] for k in range(m))
            for i,k in links.items():jj[k]=jj[k]+jj[i]
            return (clean(np.array(jj)[active])*wt[sel]).reshape(active.sum(),-1).T
        return clean(y)
    def residual(q,sel):return (predict(q,sel)-target[sel])*wt[sel]
    sol=least_squares(lambda a:residual(fill(a),mask).ravel(),q0[active],bounds=(lb[active],ub[active]),jac=lambda a:predict(fill(a),mask,True),loss='soft_l1',f_scale=.075,x_scale='jac',max_nfev=maxiter,ftol=1.e-7)
    q=fill(sol.x)
    return q, int(sol.success),sol.nfev,sol.cost

def velocity_trials(q,j,base,Z):
    V,U,Y,valid,err,T,ix=base
    def clean(x):return x-(x@T)@T.T
    start=np.array([q[0]+q[1]*Z[j],q[12]])
    def loss(a):
        u=stellar(q,V,U,a[:1],a[1:])[0][0]
        return clean(u-Y[j])[valid[j]]
    r=least_squares(loss,start,bounds=(start-95,start+95),loss='soft_l1',f_scale=.075)
    H=np.linalg.pinv(r.jac.T@r.jac)*np.mean(r.fun*r.fun)
    return dict(v_fit_ok=int(r.success),v12=r.x[0],v3=r.x[1],v12_err=np.sqrt(H[0,0]),v3_err=np.sqrt(H[1,1]),rho=H[0,1]/np.sqrt(H[0,0]*H[1,1]),start12=start[0],start3=start[1])
