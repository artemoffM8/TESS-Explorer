"""Recompute the single-template velocity control using 20 local data sets."""
import csv
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
C = 299792.458
TAU = 2*np.pi
TRIALS = 65536


def read(member):
    with (HERE.parent / (member + '.csv')).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def save(file, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with (HERE/file).open('w', newline='') as f:
        out = csv.DictWriter(f, fieldnames=fields, lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


def col(rows, field):
    return np.array([float(r[field]) for r in rows])


def solve(x, y):
    a, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    if rank != x.shape[1]:
        raise ValueError('Insufficient design rank')
    return a


def holdout(data):
    """Residual matrix for a separate, unweighted linear ephemeris in each training fold."""
    g, t, n, y = [col(data, key) for key in ('group','btjd','cycle','delta_s')]
    x = np.column_stack((np.ones_like(n), (n-n.mean())/np.ptp(n)))
    h = np.eye(len(n))
    for group in np.unique(g):
        test = g == group
        h[np.ix_(test, ~test)] -= x[test] @ solve(x[~test], np.eye(sum(~test)))
        h[test] /= np.sqrt(len(np.unique(g))*sum(test))
    return t, y, h


def kepler(o, t, advance=0., velocity=False):
    """Advance the mean anomaly by a fraction of a cycle."""
    p, t0, e, deg = [float(o[k]) for k in ('period_tdb_d','tperi_btjd','e','omega_deg')]
    w = np.deg2rad(deg)
    m = TAU * np.remainder((t-t0)/p+advance, 1.)
    E = m + e*np.sin(m)
    for _ in range(12):
        step = (E-e*np.sin(E)-m)/(1-e*np.cos(E))
        E -= step
        if np.max(np.abs(step)) < 1.e-13:
            break
    assert np.max(np.abs(E-e*np.sin(E)-m)) < 1.e-12
    c, s, q = np.cos(E), np.sin(E), np.sqrt(1-e*e)
    if velocity:
        return q*(q*c*np.cos(w)-s*np.sin(w))/(1-e*c)
    return (c-e)*np.sin(w)+q*s*np.cos(w)


def models(o, primary, rv_time, rv_kms, inner_phase=None, ntrial=TRIALS):
    """The optional inner_phase is in cycles, matching the RV epochs."""
    t, y, h = holdout(primary)
    if inner_phase is None:
        inner_phase = (rv_time-float(o['inner_epoch_btjd']))/float(o['inner_tdb_d'])
    phi = TAU*inner_phase
    x = np.column_stack((np.ones_like(phi), np.cos(phi), np.sin(phi)))
    p = float(o['period_tdb_d'])
    out = {'linear_s': np.linalg.norm(h@y), 'phase_trials':ntrial}
    def circle(period):
        w = TAU / period
        a, b = solve(np.column_stack((x, np.cos(w*rv_time), np.sin(w*rv_time))), rv_kms)[-2:]
        def delay(turn):
            wt = w*t+TAU*turn
            return (a*np.sin(wt)-b*np.cos(wt))*86400/(w*C)
        return delay, np.hypot(a,b)
    year, _ = circle(365.25)
    out['year_s'] = np.linalg.norm(h@(y-year(0)))
    circular, out['circular_K_kms'] = circle(p)
    k = solve(np.column_stack((x, kepler(o,rv_time,velocity=True))),rv_kms)[-1]
    out['catalogue_signed_K_kms'] = k
    coef = k*p*86400*np.sqrt(1.-float(o['e'])**2)/(TAU*C)
    def eccentric(turn):
        return coef*kepler(o,t,turn)
    for label, func in (('circular',circular),('catalogue',eccentric)):
        real = np.linalg.norm(h@(y-func(0)))
        out[label+'_s'] = real
        hits = 0
        for start in range(0,ntrial,2048):
            offsets = (np.arange(start, min(start+2048,ntrial))[:,None]+.5)/ntrial
            rms = np.linalg.norm((y - func(offsets)) @ h.T, axis=1)
            hits += int(np.sum(rms <= real+1.e-9))
        out[label+'_hits'] = hits
        out[label+'_fraction'] = hits / ntrial
    return out


def accepted(r):
    return (r['valid']=='true' and r['reason']=='0' and
            np.isfinite(float(r['btjd'])) and np.isfinite(float(r['rv_kms'])) and
            np.isfinite(float(r['err_kms'])) and float(r['err_kms'])>0)


def main():
    olist, timing, rv, scores = [read('cohort/'+k) for k in
        ('input/orbits','input/timing','input/epochs','results/single_rv')]
    blind = read('tests/input/blind_velocities')
    rows = []
    for o in olist:
        tic = o['tic']
        primary = [r for r in timing if r['tic']==tic and r['secondary']=='0']
        all_rv = [r for r in rv if r['tic']==tic]
        good = [r for r in all_rv if accepted(r)]
        original, = [r for r in scores if r['tic']==tic]
        assert int(original['accepted']) == len(good)
        row = dict(tic=tic, gaia_dr4_id=o['source_id'], period_tdb_d=o['period_tdb_d'],
                   seasons=len(set(r['group'] for r in primary)), primary_bins=len(primary),
                   n_rvs_single=len(all_rv), used=len(good), status='insufficient')
        if len(good)>5:
            row.update(status='single_template', **models(o,primary,col(good,'btjd'),col(good,'rv_kms')))
            np.testing.assert_allclose(row['catalogue_s'],float(original['held_fixed_s']),rtol=0,atol=1.e-6)
        rows.append(row)
        if tic == '311699919':
            # Verify the same arithmetic on the component-specific inputs with their own phase convention.
            check = models(o,primary,col(blind,'btjd'),col(blind,'v12'),col(blind,'phase'))
            np.testing.assert_allclose([check['circular_s'], check['year_s']], [48.0,262.5],atol=.051)
            print('Component-specific cross-check only:',check)
    assert len(rows)==20 and sum(r['used'] for r in rows)==549
    save('one_template.csv',rows)
    print('Single-template tests:',sum(r['status']=='single_template' for r in rows))


if __name__ == '__main__':
    main()
