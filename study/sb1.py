"""Compare the released single-template RVs with a linear combination of velocities from the split profiles.
This is descriptive. These measurements share photons. The coefficients are not flux fractions."""
from core import *
from astropy.time import Time
import gzip,io
def calculate():
    for table,file in [('nss_two_body_orbit_0','nss_all'),('nss_resolved_pair_0','nss_resolved_pair')]:
        raw=list(csv.DictReader(io.StringIO(gzip.decompress((I/'gaia'/(table+'.gz')).read_bytes()).decode())))
        for row in inp(file):
            assert any(all(row[k]==v for k,v in q.items()) for q in raw if q['source_id']==primary['source_id'])
    rv=np.load(D/'refit/spectra/observations.npz')
    t=Time(2455197.5,rv['obs_time_rv'],format='jd',scale='tcb').tdb.jd-2457000
    values0,err=rv['radial_velocity'].astype(float),rv['radial_velocity_error'].astype(float)
    ref=read(D/'refit/input/separated.csv')
    assert np.max(abs(t-values(ref,'btjd')))<1.e-6
    sb=inp('nss_inner')[0];g0=float(sb['center_of_mass_velocity'])
    d0=float(neighbor['radial_velocity'])
    rows=[];curves=[]
    for case in ('free','best'):
        m=next(r for r in out('profile') if r['mode']=='base' and r['name']==case)
        p0,t0,p,e,tau0,w,inc,node0,ka,kb,k1,gam=arr(m,'p_in ep_in period e peri omega inclination node_AB K12 K3 K1 g_primary')
        a=ka*p*DAY*np.sqrt(1-e*e)/(2*pi*AU*np.sin(np.deg2rad(inc)))
        x,v=kepler(t,inc,node0,p,e,tau0,w,a)
        ph=((t-x[:,2]*AU/(C*DAY)-t0)/p0)%1
        fast=-np.sin(2*pi*ph)
        va=v[:,2]*AU/DAY+k1*fast
        vc=-v[:,2]*AU/DAY*kb/ka
        for cut,M in [('all',np.isfinite(values0)),('flag0',rv['outlier_status']==0),('clean',values(ref,'blend')==0)]:
            for label,model,base in [('circle',fast,0.),('mix',va-vc,vc),('independent',np.c_[va,vc],0.)]:
                X=np.column_stack([np.ones(len(t)),model])
                q=(values0-base)[M]
                def fit(keep):
                    Z=X[M][keep]/err[M][keep,None]
                    return np.linalg.lstsq(Z,q[keep]/err[M][keep],rcond=None)[0]
                b=fit(np.ones(len(q),bool))
                pred=base+X@b;res=values0[M]-pred[M]
                bhat=np.array([fit(np.arange(len(q))!=i) for i in range(len(q))])
                std=np.std(bhat,axis=0)*np.sqrt(len(q)-1)
                # Fitted RV amplitude and gamma if the predicted blended velocities
                # were described only by a sinusoid at the short period.
                y=np.c_[np.ones(len(t)),fast][M]/err[M,None]
                short=np.linalg.lstsq(y,pred[M]/err[M],rcond=None)[0]
                rows.append(dict(case=case,cut=cut,N=len(q),test=label,gamma=b[0],jack=std[0],coeff=b[1],second=b[2] if len(b)>2 else '',rms=rms(res),chi2=sum((res/err[M])**2),gamma_short=short[0],K_short=short[1],diff_vs_SB1=b[0]-g0,relative_D=d0-b[0]))
                if label=='mix' and cut=='all':
                    curves.extend(dict(case=case,btjd=t[i],obs=values0[i],se=err[i],v_A=va[i]+gam,v_C=vc[i]+gam,fit=pred[i]) for i in range(len(t)))
    write('sb1_tests',rows);write('sb1_composite',curves)
if __name__=='__main__':calculate()
