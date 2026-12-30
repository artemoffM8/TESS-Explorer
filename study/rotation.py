"""An angle-dependent width by itself does not establish rotation. Test constant angular rates."""
from core import *
from scipy.optimize import minimize_scalar
def data():
    trans={r['transit_id']:float(r['t_tcb'])/365.25 for r in read(D/'dcheck/al.csv')}
    r=read(D/'dcheck/image_widths.csv')
    v=lambda k:values(r,k)
    t=np.array([trans[w['transit_id']] for w in r])
    clear=(v('flag64')==0)&(v('ipd')<.09)
    return r,v,t,clear
def calculate():
    r,v,t,clear=data()
    G=v('group')
    h=v('angle')
    result=[];profiles=[]
    for typ,mask in [('clean',clear),('adj',clear),('wide',clear&(abs(v('ac'))>1.77)&(abs(v('al'))>.6)),('all',t<100.)]:
        for y in ['delta_al','dvar_al','D_al','A_al']:
            Y=v(y)
            M=mask&np.isfinite(Y)
            Z=np.c_[np.ones(len(h)),t]
            if typ=='adj':Z=np.c_[Z,v('fov')-1,v('bg')/50.,np.eye(7)[v('ccd_row').astype(int)-1,1:],v('gate0')/8]
            def sample(m,omega):
                a=np.deg2rad(2*(h-t*omega))
                X=np.c_[Z,np.cos(a),np.sin(a)]
                b=np.linalg.lstsq(X[m],Y[m],rcond=None)[0];res=Y-X@b
                return rms(res[m]),np.hypot(*b[-2:]),np.rad2deg(np.arctan2(b[-1],b[-2]))/2%180,res
            def optimum(m):
                rates=np.arange(-15.,16.)
                f=lambda x:sample(m,x)[0]
                z=rates[np.argmin([f(rate)for rate in rates])]
                return minimize_scalar(f,bounds=(z-1,z+1),method='bounded').x
            best=optimum(M)
            stats=sample(M,best)
            groups=np.unique(G[M])
            ja=[];cv=[];null=[]
            for g in groups:
                train=M&(G!=g);test=M&(G==g)
                est=optimum(train);ja.append(est)
                cv.extend(sample(train,est)[3][test]);null.extend(sample(train,0)[3][test])
            se=np.sqrt(len(ja)-1)*np.std(ja)
            result.append(dict(cut=typ,col=y,groups=len(groups),N=M.sum(),years=np.ptp(t[M]),rate_deg_yr=best,jack=se if abs(best)<15.95 else "",boundary=int(abs(best)>=15.95),angle0=stats[2],amplitude=stats[1],rms=stats[0],static_rms=sample(M,0)[0],cv_rms=rms(cv),cv_static_rms=rms(null)))
            if typ in ('adj','clean') and y in ('delta_al','dvar_al'):
                for rate in np.arange(-12,12.01,.25):
                    err,amp,phase,_=sample(M,rate)
                    profiles.append(dict(cut=typ,col=y,rate=rate,amp=amp,phase=phase,rms=err))
    write('rotation',result);write('rotation_profile',profiles)
if __name__=='__main__':calculate()
