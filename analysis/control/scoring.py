"""Equal-season scoring and phase controls using the two-component velocity extractions."""
import csv
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
C = 299792.458
TAU = 2*np.pi
TRIALS = 65536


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
