"""Independent continuous-sine check of the TESS Explorer 20-system phase screen.

Run python phase_audit.py /path/to/control/data [output_directory]
Required CSVs: orbits.csv and timing.csv. Only NumPy is needed.
"""
from pathlib import Path
import csv
import sys
import numpy as np

# Already described 2+2 or previously flagged at different levels of evidence.
# This set only defines one retrospective sensitivity check.
PRIOR = {'278956474', '45523745', '260503860', '355702950',
         '152319433', '260608573', '180946587'}
N = 8192
PI = np.pi


def read(file):
    with open(file, encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write(file, rows):
    with open(file, "w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def design_residual(x, y):
    return y - x @ np.linalg.lstsq(x, y, rcond=None)[0]


def orbit_matrix(orb, time):
    """First column is actual, remaining columns uniformly shifted Kepler curves."""
    period = float(orb['period_tdb_d'])
    tp = float(orb['tperi_btjd'])
    e = float(orb['e'])
    omega = np.deg2rad(float(orb['omega_deg']))
    rotations = np.r_[0., (np.arange(N) + .5)/N]
    m = 2*PI*np.remainder(((time-tp)/period)[:, None] + rotations[None, :], 1.)
    lo, hi = np.zeros_like(m), np.full_like(m, 2*PI)
    for _ in range(48):
        mid = (lo+hi)*.5
        high = mid-e*np.sin(mid) >= m
        lo, hi = np.where(high, lo, mid), np.where(high, mid, hi)
    angle = .5*(lo+hi)
    return (np.cos(angle)-e)*np.sin(omega) + np.sqrt(1-e*e)*np.sin(angle)*np.cos(omega)


def phase_lengths(gain, B, y, z):
    """Integrate over the competitor sine phase analytically.

    A signed-amplitude sine with orientation u=(cos a, sin a) beats the
    catalogue shape if u' Q u >= 0. Q=(B'y)(B'y)' - gain B'B. The winning
    orientations form a single interval modulo pi, including degenerate
    empty/full intervals. Intersect this arc with the far orientation arc.
    """
    s, c = B.T @ y
    gram = B.T @ B
    q11 = s*s-gain*gram[0,0]
    q22 = c*c-gain*gram[1,1]
    q12 = s*c-gain*gram[0,1]
    radius = np.hypot(q11-q22, 2*q12)
    assert np.min(radius) > 0
    centre = .5*np.arctan2(2*q12, q11-q22)
    width = .5*np.arccos(np.clip(-(q11+q22)/radius, -1., 1.))
    v, w = np.linalg.lstsq(B, z, rcond=None)[0]
    centre = (centre-np.arctan2(w,v)) % PI
    overlap = np.zeros_like(width)
    for offset in (-PI, 0., PI):
        left = np.maximum(centre-width+offset, .3*PI)
        right = np.minimum(centre+width+offset, .7*PI)
        overlap += np.maximum(0., right-left)
    return 2*width/PI, overlap/(.4*PI)


def cv_errors(x, y, z, group):
    """Refit both ephemeris coefficients and signed amplitude in every fold."""
    mean_sq, linear = [], []
    for season in np.unique(group):
        held = group==season
        train = ~held
        baseline = np.linalg.lstsq(x[train], y[train], rcond=None)[0]
        linear.append(np.mean((y[held]-x[held] @ baseline)**2))
        d = design_residual(x[train], z[train])
        scale = np.sum(d * y[train, None], axis=0)/np.sum(d*d, axis=0)
        coef = np.linalg.lstsq(x[train], y[train,None]-z[train]*scale, rcond=None)[0]
        pred = x[held] @ coef + z[held]*scale
        mean_sq.append(np.mean((y[held,None]-pred)**2, axis=0))
    return np.sqrt(np.mean(mean_sq, axis=0)), np.sqrt(np.mean(linear))


def check(orb, rows):
    tic = orb['tic']
    cols = ('cycle','btjd','delta_s','group','sector')
    cycle, t, y, group, sector = np.array([[float(r[k]) for k in cols] for r in rows]).T
    x = np.column_stack([np.ones_like(t), cycle/1000])
    z = orbit_matrix(orb, t)
    y0, z0 = design_residual(x, y), design_residual(x, z)
    gain = (y0 @ z0)**2 / np.sum(z0*z0, axis=0)
    # Use the same time scale, TDB, for trial sinusoids and Kepler shapes.
    a = 2*PI*t/float(orb['period_tdb_d'])
    B = design_residual(x, np.column_stack([np.sin(a),np.cos(a)]))
    full, far = phase_lengths(gain, B, y0, z0)
    cv, base = cv_errors(x,y,z,group)
    won = cv < base
    flags = dict(far=far<=.05, far_cv=(far<=.05)&won, full=full<=.05, full_cv=(full<=.05)&won)
    q = dict(tic=tic, previously_flagged=int(tic in PRIOR),
             subdivided=int(len(np.unique(sector)) < len(rows)),
             below_one_orbit=int(np.ptp(t)<float(orb['period_tdb_d'])),
             bins=len(y), seasons=len(np.unique(group)),
             linear_cv=base, gaia_cv=cv[0], full_fraction=full[0], far_fraction=far[0])
    for key, outcome in flags.items():
        q[key+'_passes'] = int(outcome[0])
        q[key+'_expectation'] = np.mean(outcome[1:])
    return q


def main(data, output):
    output.mkdir(parents=True, exist_ok=True)
    orbits, samples = read(data/'orbits.csv'), read(data/'timing.csv')
    rows = [check(o,[r for r in samples if r['tic']==o['tic'] and r['secondary']=='0']) for o in orbits]
    assert len(rows)==len({r['tic'] for r in rows})==20
    assert {q['tic'] for q in rows if q['previously_flagged']}==PRIOR
    write(output/'continuous_by_tic.csv', rows)
    stats=[]
    for field in ('all','previously_flagged','subdivided','below_one_orbit','311699919','at_most_seven_bins'):
        if field=='all':
            subset=rows
        elif field=='311699919':
            subset=[q for q in rows if q['tic']!=field]
        elif field=='at_most_seven_bins':
            subset=[q for q in rows if q['bins']>7]
        else:
            subset=[q for q in rows if not q[field]]
        agg=dict(excluded='none' if field=='all' else field, n=len(subset), rotations=N)
        for key in ('far','far_cv','full','full_cv'):
            for end in ('_passes','_expectation'):
                agg[key+end]=sum(q[key+end] for q in subset)
        stats.append(agg)
    write(output/'continuous_summary.csv',stats)


if __name__=='__main__':
    main(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parent)
