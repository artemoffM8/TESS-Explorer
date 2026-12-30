"""Reproduce the supplied phase control, then calibrate it on uniform orbit rotations."""
import numpy as np
from test20 import load
from scoring import col,holdout,kepler,TAU,save

# The sine has signed amplitude. A shift by half a cycle is the same fit.
offsets=np.arange(720)/720
distance=np.abs((offsets+.25)%.5-.25)
far=distance>=.15
assert far.sum()==289
ntrial=32768

def calculate(user):
    ident=user['tic']
    tic=ident.rstrip('B')
    cat=next(r for r in load('phase/catalogue') if r['tic']==tic)
    orbit=next(r for r in load('orbits') if r['tic']==tic)
    rows=[r for r in load('phase/TESS-20-OC') if r['secondary']=='0' and r['tic']==ident]
    t,g,N,y,z=(col(rows,k) for k in ('btjd','group','cycle','delta_s','gaia_s'))
    X=np.c_[N*0+1,N/1000]
    R=np.eye(len(y))-X@np.linalg.pinv(X)
    U=R@y
    m=TAU*t/float(cat['p_gaia'])
    A=np.c_[np.sin(m),np.cos(m)]
    B=R@A
    T=np.linalg.pinv(B)
    bt=T
    phi=TAU*offsets
    a0,b0=np.cos(phi),np.sin(phi)
    h=holdout(rows)[2]
    base=np.linalg.norm(h@y)
    def score(shape):
        projected=shape@R
        gain=(projected@U)**2/np.sum(projected**2,axis=1)
        coeff=projected@bt.T
        v=coeff[:,0,None];w=coeff[:,1,None]
        # Rotate the fitted fundamental representing each candidate orbit.
        c=v*a0-w*b0
        d=w*a0+v*b0
        numer=(c*(U@B[:,0])+d*(U@B[:,1]))**2
        q=B.T@B
        denom=c*c*q[0,0]+2*c*d*q[0,1]+d*d*q[1,1]
        power=numer/denom
        hits=power>=gain[:,None]
        pred=np.zeros_like(shape)
        for group in np.unique(g):
            test=g==group
            r=np.eye(sum(~test))-X[~test]@np.linalg.pinv(X[~test])
            a=shape[:,~test]@r
            scale=(a@y[~test])/np.sum(a*a,axis=1)
            pred[:,test]=scale[:,None]
        held=np.linalg.norm((h@y)[None,:]-pred*(shape@h.T),axis=1)
        return (np.mean(hits,axis=1),np.mean(hits[:,far],axis=1),held,
                np.sqrt(np.maximum(0,(U@U-gain)/len(y))),distance[np.argmax(power,axis=1)])
    total,remote,held,rms,offset=[q[0] for q in score(z[None,:])]
    # Check nominal CV via explicit OLS on each training set, including signed scale.
    design=np.c_[X,z]
    group_errors=[]
    for group in np.unique(g):
        test=g==group
        fit=np.linalg.lstsq(design[~test],y[~test],rcond=None)[0]
        group_errors.append(np.mean((y[test]-design[test]@fit)**2))
    np.testing.assert_allclose(held,np.sqrt(np.mean(group_errors)),atol=1.e-6,rtol=0.)
    # 145 distinct signed-sine orientations, both endpoints included.
    d0=TAU*np.arange(108,253)/720
    angle=np.arctan2(*(bt@(R@z))[::-1])
    candidate=np.c_[np.cos(d0+angle),np.sin(d0+angle)]@B.T
    rawpower=(candidate@U)**2/np.sum(candidate**2,axis=1)
    direct=np.mean(np.sqrt(np.maximum(0,(U@U-rawpower)/len(y)))<=rms)
    assert (direct<=.05)==(remote<=.05)
    # Check that the generated curve and stored one agree up to scale and linear terms.
    z0=kepler(orbit,t)
    assert abs(np.corrcoef(R@z,R@z0)[0,1])>.99999999
    cols=dict(rms_gaia=rms,rms_linear=np.mean(U*U)**.5,held_gaia=held,held_linear=base,
              frac_all=total,frac_far=remote,best_sine_offset_cyc=offset)
    for k,num in cols.items():
        margin=.050001 if k.startswith(('rms','held')) else .0005001
        assert abs(num-float(user[k]))<=margin,(ident,k,num,user[k])
    assert (remote<=.05 and held<base)==bool(int(user['passes']))
    # Synthetic catalogue phases only. Hold observed timing, gaps and eccentricity fixed.
    values=[]
    for start in range(0,ntrial,256):
        shifts=(np.arange(start,start+256)+.5)/ntrial
        values.append(score(kepler(orbit,t,shifts[:,None])))
    a,b,c,d,_=map(np.concatenate,zip(*values))
    broad=a<=.05
    selected=b<=.05
    same=d<=rms+1.e-9
    return dict(tic=ident,count_in_family=int(tic==ident),**cols,
                ratio=rms/(np.mean(U*U)**.5),far_pass=int(remote<=.05),
                both_pass=int(remote<=.05 and held<base),all_sine_pass=int(total<=.05),
                stored=float(cat['phase_fraction']),rotations=ntrial,full_kepler_fraction=np.mean(same),
                far_145=direct,held_kepler_fraction=np.mean(c<=held+1.e-9),null_far=np.mean(selected),null_both=np.mean(selected&(c<base)),
                null_sine_all=np.mean(broad),null_sine_all_held=np.mean(broad&(c<base)))

def main():
    allrows=[calculate(u) for u in load('phase/TESS-20-phase-control')]
    save('results/recheck21.csv',allrows)
    rows=[q for q in allrows if q['count_in_family']]
    assert len(rows)==len(set(q['tic'] for q in rows))==20
    print('corr',np.corrcoef(col(rows,'frac_all'),col(rows,'stored'))[0,1])
    print('RMS ratio rank',sorted((q['ratio'],q['tic'])for q in rows)[:5])
    stats=[]
    for field in ('far','both','sine_all','sine_all_held'):
        prob=col(rows,'null_'+field)
        count=sum((q['frac_far' if field in ('far','both') else 'frac_all']<=.05) and
                  (field in ('far','sine_all') or q['held_gaia']<q['held_linear']) for q in rows)
        # Exact distribution of the count under independent draws on this finite grid.
        pmf=np.array([1.])
        for a in prob:pmf=np.convolve(pmf,[1-a,a])
        stats.append(dict(test=field,n=len(rows),actual=count,expected=sum(prob),minimum=min(prob),
                          maximum=max(prob),tail_conditional=sum(pmf[int(count):])))
    save('results/calibration.csv',stats)
    print('Full shifted Kepler curves pass 5%',sum(q['full_kepler_fraction']<=.05 for q in rows))
    print('full below', [q['tic'] for q in rows if q['full_kepler_fraction']<=.05])
if __name__=='__main__':main()
