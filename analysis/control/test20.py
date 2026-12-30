"""Exploratory application of the same imposed two-profile spectral model to all 20."""
import csv, sys
import numpy as np
from scoring import HERE, col, holdout, kepler, models, save, TAU, C, solve

def load(name):
    with (HERE/'data'/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

def diagnostic(o,r,primary):
    t, y, h = holdout(primary)
    rt,rv,phi = (col(r,k) for k in ('btjd','v12','phase'))
    x = np.c_[rt*0+1,np.cos(TAU*phi),np.sin(TAU*phi)]
    def error(X):
        return np.mean((rv-X@solve(X,rv))**2)**.5
    def circle(p):
        return np.c_[x,np.cos(TAU*rt/p),np.sin(TAU*rt/p)]
    p=float(o['period_tdb_d'])
    a,b=solve(circle(p),rv)[-2:]
    w=TAU/p
    delay=(a*np.sin(w*t)-b*np.cos(w*t))*86400/(w*C)
    # Explicit fits within each season as a check on the projection matrix.
    n=col(primary,'cycle')
    Z=np.c_[n*0+1,n/1000]
    groups=col(primary,'group')
    def score(y0):
        mse=[]
        for i in np.unique(groups):
            test=groups==i
            diff=y0[test]-Z[test]@solve(Z[~test],y0[~test])
            mse.append(np.mean(diff**2))
        return np.sqrt(np.mean(mse))
    np.testing.assert_allclose(score(y-delay),np.linalg.norm(h@(y-delay)),rtol=1.e-7,atol=1.e-7)
    spec=models(o,primary,rt,rv,phi)
    ecc=np.c_[x,kepler(o,rt,velocity=True)]
    scale=solve(ecc,rv)[-1]*p*86400*np.sqrt(1.-float(o['e'])**2)/(TAU*C)
    np.testing.assert_allclose(score(y-scale*kepler(o,t)),spec['catalogue_s'],rtol=1.e-7,atol=1.e-7)
    return dict(**spec,rv_base_kms=error(x),rv_circular_kms=error(circle(p)),
                rv_year_kms=error(circle(365.25)),rv_catalogue_kms=error(ecc))

def analyse(mode):
    rows=[]
    times=load('timing')
    for o in load('orbits'):
        tic=o['tic']
        primary=[r for r in times if r['tic']==tic and r['secondary']=='0']
        r=load('rv_'+mode+'/'+tic)
        if tic=='311699919':
            ref=load('blind_velocities' if mode=='fit' else 'seed_all')
            for k in ['btjd','phase','v12','v3']:
                np.testing.assert_allclose(col(r,k),col(ref,k),rtol=0,atol=0.005 if k in ('v12','v3') else 1.e-7)
        diagnostics=diagnostic(o,r,primary)
        nbad=len({a['block'] for a in r if a['train_ok']=='0'})
        nfail=sum(a['v_fit_ok']=='0' for a in r)
        bound1=int(sum(col(r,'edge1')))
        bound2=int(sum(abs(col(r,'v3')-col(r,'start3'))>=94.99))
        rows.append(dict(tic=tic,period_days=o['period_tdb_d'],n_rv=len(r),blocks=len(set(a['block'] for a in r)),
            seasons=len(set(a['group'] for a in primary)),bins=len(primary),
            bad_train_blocks=nbad,bad_rv_fits=nfail,edge1=bound1,edge2=bound2,
            median_width1=np.median(col(r,'width1')),median_width2=np.median(col(r,'width2')),
            median_innerK=np.median(col(r,'inner_K')),median_rv1_err=np.median(col(r,'v12_err')),
            **diagnostics))
    assert len(rows)==20
    for model in ['circular','catalogue']:
        f=model+'_hits'
        for a in rows:
            a[model+'_rank']=1+sum(b[f]<a[f] for b in rows)
    rows.sort(key=lambda r:r['catalogue_rank'])
    save('results/'+mode+'20.csv',rows)
    print(mode, 'TIC, N, bad, edge1, edge2, base, annual, circular, phase%, eccentric, phase%, RV base, annual, circular, eccentric')
    for a in rows:
        print(a['tic'],a['n_rv'],a['bad_train_blocks'],a['edge1'],a['edge2'],
              *(round(a[k]*(100 if 'fraction' in k else 1),3) for k in ('linear_s','year_s','circular_s','circular_fraction','catalogue_s','catalogue_fraction','rv_base_kms','rv_year_kms','rv_circular_kms','rv_catalogue_kms')))
if __name__=='__main__':
    (HERE/'results').mkdir(exist_ok=True)
    for mode in sys.argv[1:] or ['fit','seed']:analyse(mode)
