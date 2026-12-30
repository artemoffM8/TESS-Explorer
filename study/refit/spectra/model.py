"""Photospheric line profiles on native Gaia wavelength grid. km/s, days, radians."""
from pathlib import Path
import numpy as np
from astropy.time import Time
from scipy.optimize import least_squares
import csv,json
ROOT=Path(__file__).resolve().parent
P=json.loads((ROOT/'parameters.json').read_text())['params']
def save(name,rows):
    cols=list(dict.fromkeys(k for r in rows for k in r))
    with (ROOT/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(rows)
D=dict(np.load(ROOT/'observations.npz'))
def data(tcb_time):return Time(2455197.5,tcb_time,format='jd',scale='tcb').tdb.jd-2457000
t=data(D['obs_time_rv'])
tn=data(D['n_obs_time_rv'])
def kepler(obs,p=P):
    M=2*np.pi*(obs+(2455197.5-2457936.875)-p['t_periastron'])/p['period']
    e=p['eccentricity'];E=M+e*np.sin(M);omega=np.deg2rad(p['arg_periastron'])
    for _ in range(10):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    delay=p['x_s']*(np.cos(E)-e)+p['y_s']*np.sqrt(1-e*e)*np.sin(E)
    W=((1-e**2)*np.cos(omega)*np.cos(E)-np.sqrt(1-e**2)*np.sin(omega)*np.sin(E))/(1-e*np.cos(E))
    return W,delay
W,delay=kepler(D['obs_time_rv'])
phase=(t-P['t0_fit']-P['scale']*delay/86400)/P['p_fit']%1
z=-np.sin(2*np.pi*phase)
A=P['5776922950917344640'];B=P['5776922950918241664']
ra=(B['ra']-A['ra'])*3600*np.cos(np.deg2rad(A['dec']))+(B['pmra']-A['pmra'])*(t-936.875)/365250
dec=(B['dec']-A['dec'])*3600+(B['pmdec']-A['pmdec'])*(t-936.875)/365250
angle=D['scan'];al=ra*np.sin(angle)+dec*np.cos(angle);ac=ra*np.cos(angle)-dec*np.sin(angle)
C=299792.458;KPH=P['k_ph_kms']
groups=np.r_[0,np.cumsum(np.diff(t)>1)]
clear=(D['flags']==0);far=(abs(ac)>1.77)&clear
allp=np.ones(len(t),bool)
BC=D['rad_vel_bary_corr'];scan=np.nan_to_num(angle)
epoch=(t-t.min())/365.25
year=np.c_[np.sin(2*np.pi*epoch),np.cos(2*np.pi*epoch)]
direction=np.c_[np.sin(scan),np.cos(scan)]
angle2=np.c_[np.sin(2*scan),np.cos(2*scan)]
wavelength=D['wave']
ca=np.array([850.035,854.444,866.452,860.075])
h=np.array([850.482,854.773,866.740,860.075])
# center-on-pixel offsets from the nearest RVS sample for each rest wavelength.
pix=np.argmin(abs(ca[:,None]-wavelength),axis=1)
def inputs(width=48,deg=1):
    ix=pix[:,None]+np.arange(-width,width+1)
    x=wavelength[ix]
    vca=(x/ca[:,None]-1)*C;vh=(x/h[:,None]-1)*C
    y=1-D['flux'][:,ix].astype(float);err=D['flux_error'][:,ix].astype(float)
    valid=np.isfinite(y+err)&(err>0)
    y=np.where(valid,np.clip(y,-.6,.9),0.)
    T=np.linalg.qr(np.vander(np.linspace(-1,1,x.shape[1]),N=deg+1))[0]
    return vca,vh,y,valid,err,T,ix
data0=inputs()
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
def fit(mask=allp,base=data0,common=True,freeK=False,fix=None,nuis=None,link=False,rvs=None,exclude=(),eta=0,weights=False,extra=None,start=None,Z=z,orb=W,maxiter=55,spare=False):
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
    loss=np.sum(.075**2*(np.hypot(1.,residual(q,allp)/.075)-1),axis=(1,2))
    d=dict(n=int(mask.sum()),cost=sol.cost,converged=int(sol.success),gamma12=q[0],gamma3=q[12],Kinner=q[1],Kleak=q[13],K12=q[2],K3=q[14],b12=q[2]/KPH,b3=q[14]/KPH,sCa12=q[3],sCa3=q[15],sH12=q[7],sH3=q[19])
    if spare:return d,q,loss,predict(q,allp),target
    return d,q,loss
if __name__=='__main__':
    print('geometry',len(t),clear.sum(),far.sum(),np.sum(abs(ac)>1.77),np.sum(abs(ac)<.885))
    for kw in [{},{'mask':far},{'freeK':True},{'common':False},{'nuis':year}]:
        d,q,loss=fit(**kw);print(d,flush=True)
