"""Retrospective checks. Period axis is uniform in frequency, in cycles/day."""
import csv
import numpy as np
from scoring import HERE, col, holdout, kepler, save, TAU, C, solve
from test20 import load

def trials(r,primary,o,threshold,ecc_threshold,K):
    tic=o['tic']
    rt,rv,phi,block=(col(r,k) for k in ('btjd','v12','phase','block'))
    t,y,h=holdout(primary)
    x=np.c_[rt*0+1,np.cos(TAU*phi),np.sin(TAU*phi)]
    m=np.eye(len(rt))-x@np.linalg.pinv(x)
    w=TAU/float(o['period_tdb_d'])
    def test(delay):
        return np.linalg.norm((y-delay)@h.T,axis=-1)
    def integrated(a,b,omega):
        return (a*np.sin(omega*t)-b*np.cos(omega*t))*86400/(omega*C)
    fit=np.linalg.pinv(np.c_[x,np.cos(w*rt),np.sin(w*rt)])[-2:]
    np.testing.assert_allclose(test(integrated(*(fit@rv),w)),threshold,rtol=1.e-7)
    v=m@rv
    rng=np.random.default_rng([20261230,int(tic)])
    n=20000
    shuffled=np.take(v,np.argsort(rng.random((n,len(rt))),axis=1))
    ib=np.unique(block,return_inverse=True)[1]
    flipped=v*rng.choice([-1,1],(n,max(ib)+1))[:,ib]
    def count(s):
        coef=fit@s.T
        return np.sum(test(integrated(coef[0,:,None],coef[1,:,None],w))<=threshold+1.e-9)
    # Marginalize constant and short orbit numerically before each two-column solve.
    def scan(period):
        omega=(TAU/np.asarray(period))[:,None]
        u=np.cos(omega*rt)@m
        q=np.sin(omega*rt)@m
        sq=lambda a,b:np.sum(a*b,axis=1,keepdims=True)
        uu,qq,uq=sq(u,u),sq(q,q),sq(u,q)
        den=uu*qq-uq**2
        assert np.min(den)>1.e-12
        a=(sq(u,v)*qq-sq(q,v)*uq)/den
        b=(sq(q,v)*uu-sq(u,v)*uq)/den
        error=test(integrated(a,b,omega))
        return error,np.hypot(a,b)[:,0],np.mean((v-u*a-q*b)**2,axis=1)**.5
    p=1./np.linspace(1/1500,1/60,12001)
    err,amp,scatter=scan(p)
    use=err<=threshold+1.e-9
    if tic=='311699919':
        idx=np.flatnonzero(use)
        windows=[]
        for group in np.split(idx,np.flatnonzero(np.diff(idx)>1)+1):
            if not len(group):continue
            i=group[np.argmin(err[group])]
            windows.append(dict(low_d=min(p[group]),high_d=max(p[group]),best_grid_d=p[i],
                                rms_s=err[i],rv_K=amp[i],rv_rms=scatter[i],n=len(group)))
        save('results/windows.csv',windows)
        print('windows',windows,flush=True)
        periods=np.array([365.25,float(o['period_tdb_d']),681.2])
        check,aa,ss=scan(periods)
        save('results/periods.csv',[dict(period_d=d,rms_s=e,K_kms=a,rv_rms_kms=s)
            for d,e,a,s in zip(periods,check,aa,ss)])
        for d,e,s in zip(periods,check,ss):
            a=TAU/d
            z=np.c_[x,np.cos(a*rt),np.sin(a*rt)]
            b=solve(z,rv)
            np.testing.assert_allclose(s,np.mean((rv-z@b)**2)**.5,atol=1.e-7)
            np.testing.assert_allclose(e,test(integrated(*b[-2:],a)),atol=1.e-7)
        save('results/scan.csv',[dict(period_d=d,rms_s=e,K_kms=a,rv_rms_kms=s)
            for d,e,a,s in zip(p,err,amp,scatter)])
    donors=load('foreign')
    aux=load('scales')
    assert len(donors)==len(aux)==5247
    ds=[{**a,**b} for a,b in zip(donors,aux)
        if 100<=float(a['P_out'])<=1500 and a['gaia_dr4_source_id']!=o['source_id']]
    # Bisection handles donor eccentricities close to unity.
    phase=TAU*np.remainder((t-(col(ds,'t_periastron_bjd')[:,None]-2457000))/col(ds,'P_out')[:,None],1.)
    lo,hi=np.zeros_like(phase),np.full_like(phase,TAU)
    ecc=col(ds,'e_out')[:,None]
    for _ in range(52):
        a=(lo+hi)*.5
        gt=a-ecc*np.sin(a)>phase
        lo,hi=np.where(gt,lo,a),np.where(gt,a,hi)
    arg=np.deg2rad(col(ds,'omega_out_deg'))[:,None]
    shape=np.sin(arg)*(np.cos(a)-ecc)+np.cos(arg)*np.sqrt(1-ecc**2)*np.sin(a)
    A=K/w*86400/C*np.sqrt(1-float(o['e'])**2)
    result=dict(n_draws=n,permuted_hits=count(shuffled),block_sign_hits=count(flipped),
                n_freq=len(p),freq_hits=int(use.sum()),inside_scan=int(60<=TAU/w<=1500),
                n_donor=len(ds))
    for label,coeff in [('native',60*col(ds,'predicted_ltte_min')[:,None]),('target',A)]:
        plus=test(shape*coeff)<=ecc_threshold+1.e-9
        minus=test(-shape*coeff)<=ecc_threshold+1.e-9
        result.update({label+'_plus':sum(plus),label+'_minus':sum(minus),label+'_either':sum(plus|minus)})
    return result

def main():
    objs={o['tic']:o for o in load('orbits')}
    times=load('timing')
    with (HERE/'results/fit20.csv').open() as f: rows=list(csv.DictReader(f))
    out=[]
    for a in rows:
        tic=a['tic']
        primary=[r for r in times if r['tic']==tic and r['secondary']=='0']
        result=trials(load('rv_fit/'+tic),primary,objs[tic],float(a['circular_s']),
                      float(a['catalogue_s']),float(a['catalogue_signed_K_kms']))
        print(tic,result,flush=True)
        out.append(dict(**a,**result))
    save('results/full20.csv',out)
if __name__=='__main__':main()
