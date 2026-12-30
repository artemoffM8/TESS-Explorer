"""Direct four-body integration, DOP853. AU, solar masses, TDB days. +z away from observer."""
from stars import *
from binding import wide_vec
from scipy.integrate._ivp.rk import DOP853
import ctypes as ct,subprocess
so=D/'integrator.so'
if not so.exists() or so.stat().st_mtime<(D/'integrator.c').stat().st_mtime:
    subprocess.run(['cc','-O3','-std=c99','-shared','-fPIC',str(D/'integrator.c'),'-o',str(so)],check=True)
lib=ct.CDLL(str(so));vec=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.integrate.argtypes=[vec,vec,ct.c_double,vec,ct.c_int,vec];lib.integrate.restype=ct.c_double
coef=np.ascontiguousarray(np.vstack([DOP853.A,DOP853.B]))
assert coef.shape==(13,12)
obs=inp('events');oc=inp('oc')
fl=values(oc,'secondary');cycles=values(oc,'cycle')+fl*float(inp('seeds')[0]['phase2'])
sd=np.hypot(values(oc,'err_s'),12.);yd=values(oc,'delta_s')
X=np.c_[np.ones(len(oc)),cycles/1000,fl]
def det(v):
    b=np.linalg.lstsq(X/sd[:,None],v/sd,rcond=None)[0];return v-X@b,b
def medians(n,y):
    tot=[]
    for q in oc:
        sel=[int(r['cycle'])+.5*int(r['secondary']) for r in obs if r['good']=='1' and r['sector']==q['sector'] and r['secondary']==q['secondary']]
        assert len(sel)==int(q['n'])
        ix=np.searchsorted(n,sel)
        assert np.all(n[ix]==sel)
        tot.append(np.median(y[ix]))
    return np.array(tot)
def initial(name,delta,flip,z,control):
    a=read_model(name)
    pp=next(r for r in out('profile') if r['name']==name and r['mode']=='base')
    t0,pin,omega,tau,node=arr(pp,'ep_in p_in omega peri node_AB')
    ii,io,ma,mb,mc,md=arr(a,'i_in i_out MA MB MC MD')
    if flip:ii=180-ii
    mu=np.ascontiguousarray([ma,mb,mc,0 if control else md])*MU
    a_in=sma(ma+mb,pin)
    middle=kepler(t0,io,node,PE,ec,tau,omega,a['middle_au'])
    h,j=leg(ii,node+delta)
    inn=a_in*np.array([-j,2*pi/pin*h])
    ab=middle*mc/(ma+mb+mc)
    r,v=wide_vec(z)
    v=v*DAY/AU
    d=np.array([r+v*(t0-936.875),v])
    s0=np.c_[ab-inn*mb/(ma+mb),ab+inn*ma/(ma+mb),ab-middle,d].ravel()
    assert abs(np.linalg.norm(s0[:3]-s0[3:6])-a_in)<1.e-12
    mid=[0,np.linalg.norm(inn[0,:2]),ab[0,2],-inn[0,2],np.linalg.norm(inn[1,:2])]
    mutual=np.rad2deg(np.arccos(np.clip(np.dot(np.cross(h,j),np.cross(*leg(io,node))),-1.,1.)))
    return t0,pin,mu,s0,mid,mutual,ii,a_in
def series(name,delta,flip,z,control,step=36,before=845,end=1900):
    t0,pin,mu,s0,mid,mutual,ii,a_in=initial(name,delta,flip,z,control)
    cases=[];er=0
    for direction,n in [(-1,before),(1,end)]:
        events=np.zeros((n,5))
        v=lib.integrate(s0,mu,pin/step*direction,coef,n,events)
        assert v>=0 and np.all(events[::2,3]<0) and np.all(events[1::2,3]>0)
        er=max(er,v);cases.append(events[::direction])
    a=np.vstack([cases[0],mid,cases[1]])
    n=np.arange(-before,1+end)/2
    t=t0+a[:,0];timing=(a[:,0]-n*pin)*DAY
    delay=a[:,2]*AU/C
    return n,t,timing,delay,a[:,1],mutual,ii,er
def evaluate(arg,step=36,details=False):
    name,delta,flip=arg
    a=read_model(name)
    n,t,phys,dl,d,mut,ii,err=series(*arg,1175.,False,step)
    full,lt,dist,rel=[medians(n,y) for y in (phys+dl,dl,d,phys)]
    residual,b=det(yd-full);null=det(yd-lt)[0]
    evt=fl==0
    predicted=blocked(dist,a['RA']*RS/AU,a['RB']*RS/AU,.48)*a['fTA']
    depth=predicted[evt]-values(oc,'depth')[evt]
    row=dict(model=name,node_delta=delta,flipped=int(flip),inner_i=ii,mutual_i=mut,energy_drift=err,rms_delay_only=rms(null[evt]),rms_both=rms(residual[evt]),rms_secondary=rms(residual[~evt]),chi2_timing=np.sum((residual/sd)**2),dyn_span_s=np.ptp(det(rel)[0][evt]),delta_depth_ppt=np.ptp(predicted[evt])*1000,depth_rms_ppt=np.std(depth)*1000,dyn_dP_s=-b[1]/1000)
    if details:return row,[dict(model=name,sector=o['sector'],secondary=o['secondary'],time=o['btjd'],observed_s=y,model_s=y-r,residual_s=r,sigma_s=s,delay_s=l,dyn_s=v) for o,y,r,s,l,v in zip(oc,yd,residual,sd,lt,det(rel)[0])]
    return row
def controls(arg):
    # Compare identical ABC initial conditions, with D gravitating or massless.
    # D is assigned a line-of-sight offset in AU at the Gaia reference epoch.
    rows=[]
    for k in [36,72]:
        n,t,p,h,_,_,_,err=series(*arg,0.,True,k,7600,2700)
        for z in [0.,-1175.,1175.,5000.,-5000.]:
            n1,t1,p1,h1,_,_,_,e1=series(*arg,z,False,k,7600,2700)
            assert np.array_equal(n,n1)
            diff=(p1-p)+(h1-h)
            residual=det(medians(n,p1+h1)-medians(n,p+h))[0]
            m=(t>2451545-2457000)&(t<5116)
            slope=np.polyfit(n[m],diff[m],1)
            x=diff[m]-np.polyval(slope,n[m])
            rows.append(dict(model=arg[0],delta=arg[1],flip=int(arg[2]),steps=k,z=z,drift=max(err,e1),D_peak_2000_2028_s=np.max(abs(x)),D_peak_sectors_s=np.max(abs(residual)),D_rms_sectors_s=rms(residual)))
    return rows
if __name__=='__main__':
    args=[(name,o,f)for name in ['best','solar','poor'] for f in [False,True] for o in range(0,360,10)]
    with ProcessPoolExecutor(5) as pool:rows=list(pool.map(evaluate,args))
    write('dynamics',rows)
    checks=[];obsfit=[]
    for name in ('best','solar','poor'):
        choice=min((r for r in rows if r['model']==name),key=lambda r:r['chi2_timing'])
        arg=(name,choice['node_delta'],bool(choice['flipped']))
        print(choice,flush=True)
        a,b=evaluate(arg,72,True)
        obsfit+=b
        for step in (24,36,48,72,96):
            row,b1=evaluate(arg,step,True)
            checks.append(dict(step=step,max_shift_from_72_s=max(abs(values(b,'residual_s')-values(b1,'residual_s'))),**row))
        if name=='best':
            control=controls(arg);write('controls',control);print(control[7])
    write('convergence',checks);write('nbody_timing',obsfit)
