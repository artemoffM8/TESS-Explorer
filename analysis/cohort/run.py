"""Fixed-list phase and donor-orbit controls. NumPy only, no network requests."""
import csv
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
IN = HERE / 'input'
OUT = HERE / 'results'
GRID = 4097  # includes the nominal phase, as in the original event study
C = 299792.458
DAY = 86400.
SEC_AU = 149597870.7 / C

def read(name):
    with (IN/(name+'.csv')).open(newline='',encoding='utf-8') as f:
        return list(csv.DictReader(f))

def save(name, table):
    with (OUT/(name+'.csv')).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f, fieldnames=table[0],lineterminator='\n')
        w.writeheader()
        for row in table:
            assert all(not isinstance(v,(float,np.floating)) or np.isfinite(v) for v in row.values())
            w.writerow(row)

def col(rows,key):
    return np.array([float(x[key]) for x in rows])

def shape(orb,t,advance=0.,velocity=False):
    """Dimensionless displacement, or RV divided by semi-amplitude K."""
    p,tp,e,w=(float(orb[k]) for k in ('period_tdb_d','tperi_btjd','e','omega_deg'))
    w=np.deg2rad(w)
    M=2*np.pi*np.remainder((t-tp)/p+advance,1.)
    E=M+e*np.sin(M)
    for _ in range(10):
        E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    assert np.max(np.abs(E-e*np.sin(E)-M))<1e-12
    a,b=np.cos(E),np.sin(E)
    q=np.sqrt(1-e*e)
    if velocity:
        return q*(q*a*np.cos(w)-b*np.sin(w))/(1-e*a)
    return (a-e)*np.sin(w)+q*b*np.cos(w)

def projection(X):
    assert np.linalg.matrix_rank(X)==X.shape[1]
    Q=np.linalg.qr(X,mode='reduced')[0]
    return np.eye(len(X))-Q@Q.T

def rms(y):
    return np.sqrt(np.mean(y*y,axis=-1))

def screen(orb,all_orbits,obs):
    """Primary series. Refit epoch, inner period and a signed scale for each orbit."""
    y,t,cy=(col(obs,k) for k in ('delta_s','btjd','cycle'))
    X=np.column_stack([np.ones(len(t)),(cy-cy.mean())/np.ptp(cy)])
    R=projection(X)
    yy=R@y
    own=orb['tic']
    donors=[k for k in all_orbits if k!=own]
    phases=np.arange(GRID)[:,None]/GRID
    shapes=np.vstack([shape(orb,t,phases),*[shape(all_orbits[d],t) for d in donors]])
    D=shapes@R
    # Require full rank after removing the two linear nuisance columns.
    d2=np.sum(D*D,axis=1)
    assert np.min(np.sqrt(d2))>np.finfo(float).eps*len(t)*np.linalg.norm(shapes,axis=1).max()
    coeff=(D@yy)/d2
    scores=rms(yy-coeff[:,None]*D)
    primary=scores[0]
    base=rms(yy)
    # Verify the projection calculation against explicit three-column least squares.
    V=np.column_stack([X,shapes[0]])
    b,_,rank,_=np.linalg.lstsq(V,y,rcond=None)
    assert rank==3
    np.testing.assert_allclose([rms(y-V@b),b[-1]],[primary,coeff[0]],rtol=1.e-10,atol=1.e-8)
    ties=lambda a:a<=primary+1.e-8
    phase_hits=int(sum(ties(scores[1:GRID])))
    donor_hits=int(sum(ties(scores[GRID:])))
    z=float(orb['a0_mas'])/float(orb['parallax_mas'])*np.sin(np.deg2rad(float(orb['inclination_deg'])))*SEC_AU
    row=dict(tic=own,source_id=orb['source_id'],period_tdb_d=orb['period_tdb_d'],
             primary_bins=len(obs),primary_sectors=len({q['sector'] for q in obs}),
             seasons=len({q['group'] for q in obs}),linear_s=base,own_s=primary,
             ratio=primary/base,coefficient_s=coeff[0],photocentre_scale=coeff[0]/z,
             shifted_as_good=phase_hits,shifted_total=GRID-1,phase_rank=1+phase_hits,
             phase_fraction=(1+phase_hits)/GRID,donors_as_good=donor_hits,donors_total=len(donors),
             donor_rank=1+donor_hits)
    detail=[dict(tic=own,donor_tic=d,fit_rms_s=scores[i],coefficient_s=coeff[i],
                 as_good=int(ties(scores[i]))) for i,d in enumerate(donors,GRID)]
    return row,detail,scores[:GRID]/base

def family(results,grids):
    """Exact product under independent discrete uniform shifts, conditional on this list."""
    # Ties use inclusive upper ranks for a smaller-is-better statistic.
    ranks=[np.searchsorted(np.sort(a),a,side='right') for a in grids]
    for row in results:
        freq=[np.mean(a<=row['phase_rank']) for a in ranks]
        row['family_phase_rank_fraction']=1.-np.prod(1.-np.array(freq))
        freq=[np.mean(a<=row['ratio']+1e-12) for a in grids]
        row['family_ratio_fraction']=1.-np.prod(1.-np.array(freq))

def primary(orbits,clocks):
    results=[];detail=[];grids=[]
    for tic,orb in orbits.items():
        obs=[q for q in clocks[tic] if q['secondary']=='0']
        row,block,grid=screen(orb,orbits,obs)
        results.append(row);detail.extend(block);grids.append(grid)
    family(results,grids)
    save('primary',results)
    save('donors',detail)
    return results

def dense(orbits,clocks):
    """High-resolution version of the primary timing-only check, on grid midpoints."""
    n=65536
    results=[]; grids=[]
    for tic,o in orbits.items():
        obs=[q for q in clocks[tic] if q['secondary']=='0']
        y,t,cy=(col(obs,k) for k in ('delta_s','btjd','cycle'))
        R=projection(np.column_stack([np.ones(len(t)),(cy-cy.mean())/np.ptp(cy)]))
        yy=R@y
        def score(z):
            D=z@R
            d2=np.sum(D*D,axis=1)
            assert np.min(np.sqrt(d2))>np.finfo(float).eps*len(t)*np.linalg.norm(z,axis=1).max()
            coeff=(D@yy)/d2
            return rms(yy-coeff[:,None]*D)
        base=rms(yy)
        own=score(shape(o,t)[None,:])[0]
        u=(np.arange(n)+0.5)/n
        x=np.concatenate([score(shape(o,t,batch[:,None])) for batch in np.array_split(u,16)])
        hits=int(np.sum(x<=own+1e-9))
        donors=np.array([shape(a,t) for key,a in orbits.items() if key!=tic])
        hits2=int(np.sum(score(donors)<=own+1e-9))
        results.append(dict(tic=tic,primary_bins=len(obs),linear_s=base,own_s=own,ratio=own/base,
                            phase_hits=hits,phase_n=n,phase_fraction=hits/n,
                            donor_hits=hits2,donor_n=len(donors)))
        grids.append(x/base)
    # This midpoint grid excludes the nominal phase.
    # Ranks among the n grid samples run from one to n.
    for r in results:
        r['phase_rank']=r['phase_hits']
    family(results,grids)
    for r in results:
        r.pop('phase_rank')
        r['union_bound_20']=min(1.,len(results)*r['phase_fraction'])
    save('dense',results)
    return results


def run():
    OUT.mkdir(exist_ok=True)
    orbits={o['tic']:o for o in read('orbits')}
    clock=read('timing')
    clocks={tic:[q for q in clock if q['tic']==tic] for tic in orbits}
    assert len(orbits)==20 and len(clock)==654
    results=primary(orbits,clocks)
    high=dense(orbits,clocks)
    assert len(results)==len(high)==20
    print("TIC  primary_bins  linear_s  shape_s  as_good_of_4096  donors_of_19  family_rank_fraction")
    for r,h in zip(results,high):
        assert r['tic']==h['tic'] and r['donors_as_good']==h['donor_hits']
        np.testing.assert_allclose(r['own_s'],h['own_s'],rtol=1.e-10)
        np.testing.assert_allclose(h['family_phase_rank_fraction'],1-(1-h['phase_fraction'])**20,atol=1.e-12)
        print(r['tic'],r['primary_bins'],round(r['linear_s'],2),round(r['own_s'],2),
              r['shifted_as_good'],r['donors_as_good'],round(r['family_phase_rank_fraction'],4))

if __name__=='__main__':
    run()
