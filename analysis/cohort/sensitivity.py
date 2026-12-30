"""Supplementary controls. No model selection or target-specific sign choices."""
import numpy as np
from run import read,save,OUT,col,shape,projection,rms,DAY,C

def folds(obs):
    """OLS train with one intercept and slope per series. Equal season, then series weights in scoring."""
    j,g,t,y,N=(col(obs,k) for k in ('secondary','group','btjd','delta_s','cycle'))
    types=np.unique(j)
    seasons=np.unique(g)
    if any(not np.array_equal(np.unique(g[j==k]),seasons) for k in types):
        return None
    x=(N-N.mean())/np.ptp(N)
    X=np.column_stack([v for k in types for v in (j==k,(j==k)*x)])
    ops=[]
    for group in seasons:
        h=g==group
        assert np.linalg.matrix_rank(X[~h])==X.shape[1]
        P=np.eye(len(g))
        P[:,~h]-=X@np.linalg.pinv(X[~h])
        w=np.zeros(len(y))
        for kind in types:
            block=h&(j==kind)
            w[block]=1/(len(seasons)*len(types)*block.sum())
        ops.append((~h,P,w))
    return t,y,X,ops

def cv(design,shapes=None,fixed=None):
    """For each shape, estimate its signed coefficient from training seasons only."""
    t,y,X,ops=design
    sums=0.
    for train,P,w in ops:
        yr=P@y
        if shapes is not None:
            U=shapes@P.T
            D=U[:,train]
            s=np.sum(D*D,axis=1)
            assert np.min(np.sqrt(s))>np.finfo(float).eps*len(t)*np.linalg.norm(shapes,axis=1).max()
            a=(D@yr[train])/s
            res=yr-a[:,None]*U
        elif fixed is not None:
            res=yr-P@fixed
        else:
            res=yr
        sums+=res**2@w
    return np.sqrt(sums)

def foldcheck(o,orbits,obs):
    d=folds(obs)
    if d is None:
        return dict(status='incomplete_secondary',linear_s='',own_s='',shifts_as_good='',shift_n='',donors_as_good='',donor_n='')
    t=d[0]
    donors=[k for k in orbits if k!=o['tic']]
    m=4097
    a=np.vstack([shape(o,t,np.arange(m)[:,None]/m),*[shape(orbits[k],t) for k in donors]])
    scores=cv(d,a)
    # Independent explicit least squares for the nominal phase, to check held-out scoring.
    t,y,X,ops=d
    X=np.column_stack([X,a[0]])
    check=0.
    for train,_,w in ops:
        b,_,rank,_=np.linalg.lstsq(X[train],y[train],rcond=None)
        assert rank==X.shape[1]
        check+=(y-X@b)**2@w
    np.testing.assert_allclose(scores[0],np.sqrt(check),rtol=1.e-10,atol=1.e-7)
    return dict(status='ok',linear_s=cv(d),own_s=scores[0],shifts_as_good=int(sum(scores[1:m]<=scores[0]+1e-8)),shift_n=m-1,
                donors_as_good=int(sum(scores[m:]<=scores[0]+1e-8)),donor_n=len(donors))

def seconds(o,K):
    """Projected semimajor axis divided by c in seconds."""
    return K*float(o['period_tdb_d'])*DAY*np.sqrt(1.-float(o['e'])**2)/(2*np.pi*C)

def fixed_clock(d,o,K):
    t,y,X,_=d
    z=shape(o,t)*seconds(o,K)
    R=projection(X)
    return dict(K_kms=K,a_sini_over_c_s=seconds(o,K),linear_s=rms(R@y),fixed_s=rms(R@(y-z)),
                reversed_s=rms(R@(y+z)),held_linear_s=cv(d),held_fixed_s=cv(d,fixed=z),held_reversed_s=cv(d,fixed=-z))

def rv(o,obs,d):
    """Control using catalogue single-template velocities, not component tracks."""
    usable=[q for q in obs if q['valid']=='true' and q['reason']=='0' and
            np.isfinite(float(q['rv_kms'])) and np.isfinite(float(q['err_kms'])) and float(q['err_kms'])>0]
    row=dict(tic=o['tic'],n_rows=len(obs),accepted=len(usable),status='insufficient_RVs',
             K_kms='',a_sini_over_c_s='',linear_s='',fixed_s='',reversed_s='',
             held_linear_s='',held_fixed_s='',held_reversed_s='')
    if len(usable)<=4:return row
    t,y=(col(usable,k) for k in ('btjd','rv_kms'))
    a=2*np.pi*(t-float(o['inner_epoch_btjd']))/float(o['inner_tdb_d'])
    X=np.column_stack([np.ones(len(t)),np.sin(a),np.cos(a),shape(o,t,velocity=True)])
    b,_,rank,_=np.linalg.lstsq(X,y,rcond=None)
    if rank<4:
        row.update(status='rank_deficient')
        return row
    row.update(status='single_template_only',**fixed_clock(d,o,b[-1]))
    return row

def main():
    OUT.mkdir(exist_ok=True)
    orbits={o['tic']:o for o in read('orbits')}
    spec={o['tic']:o for o in read('spectroscopic')}
    epochs=read('epochs')
    clock=read('timing')
    held=[];records=[];catalog=[]
    for tic,o in orbits.items():
        obs=[q for q in clock if q['tic']==tic]
        prim=[q for q in obs if q['secondary']=='0']
        for k,r in [('primary',prim),('joint',obs)]:
            held.append(dict(tic=tic,series=k,**foldcheck(o,orbits,r)))
        records.append(rv(o,[q for q in epochs if q['tic']==tic],folds(prim)))
        if tic in spec:
            a=spec[tic]
            for j in ('0','1'):
                d=folds([q for q in obs if q['secondary']==j])
                catalog.append(dict(tic=tic,secondary=j,orbit=a['type'],**fixed_clock(d,a,float(a['K_kms']))))
            # Verify velocity convention by differentiating the adopted delay.
            t=np.linspace(0,2000,50);h=.001
            diff=(shape(a,t+h)-shape(a,t-h))*seconds(a,1)*C/(2*h*DAY)
            np.testing.assert_allclose(diff,shape(a,t,velocity=True),atol=1.e-8)
    assert sum(r['accepted'] for r in records)==549
    assert sum(r['status']=='single_template_only' for r in records)==18
    save('held',held);save('single_rv',records);save('catalogue_rv',catalog)

if __name__=='__main__':
    main()
