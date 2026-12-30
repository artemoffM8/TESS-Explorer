"""Recompute the equal-season errors. Run with NumPy and redirect stdout to CSV."""
import csv
import sys
from pathlib import Path
import numpy as np


def read(name):
    folder = Path(__file__).resolve().parents[1] / 'tests' / 'input'
    with (folder / (name + '.csv')).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def column(rows, key):
    return np.array([float(r[key]) for r in rows])


def solve(x, y):
    coef, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    if rank != x.shape[1]:
        raise ValueError('Rank-deficient design')
    return coef


def delay(velocity_rows, t, period):
    # Fit the narrow RV component. Integrate just the long-period terms.
    omega = 2*np.pi/period
    short = 2*np.pi*column(velocity_rows, 'phase')
    long = omega*column(velocity_rows, 'btjd')
    x = np.column_stack((np.ones_like(short), np.cos(short), np.sin(short),
                         np.cos(long), np.sin(long)))
    a, b = solve(x, column(velocity_rows, 'v12'))[-2:]
    return (a*np.sin(omega*t)-b*np.cos(omega*t))*86400/(omega*299792.458)


def score(rows, vrows, period, omit):
    # The RV fit and the original extraction use their existing inputs throughout.
    # Only the linear ephemeris of the retained timing series is retrained.
    groups = column(rows, 'group').astype(int)
    cycle = column(rows, 'cycle')/1000
    x = np.column_stack((np.ones_like(cycle), cycle))
    y = column(rows, 'delta_s') - delay(vrows, column(rows, 'btjd'), period)
    kept = groups != omit
    mse = []
    for season in np.unique(groups[kept]):
        test = groups == season
        train = kept & ~test
        residual = y[test] - x[test] @ solve(x[train], y[train])
        mse.append(np.mean(residual**2))
    return np.sqrt(np.mean(mse))


def main():
    data = read('oc')
    velocities = read('blind_velocities')
    period = float(read('orbits')[0]['period'])*(1-1.550519768e-8)
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['eclipse','n_velocity','excluded_sectors','n_sectors','n_seasons',
                  'rms_catalogue_s','rms_year_s'])
    for secondary, label in enumerate(('primary', 'secondary')):
        rows = [r for r in data if int(r['secondary']) == secondary]
        for rv in (velocities, [r for r in velocities if int(r['clean'])]):
            for omit in range(5):
                dropped = [r['sector'] for r in rows if int(r['group']) == omit]
                errors = [score(rows, rv, p, omit) for p in (period, 365.25)]
                if not omit and len(rv) == 35:
                    expected = [[48.0, 262.5], [70.5, 247.6]][secondary]
                    np.testing.assert_allclose(errors, expected, atol=0.051, rtol=0)
                out.writerow([label, len(rv), '+'.join(dropped) or 'none',
                              len(rows)-len(dropped), 4-int(bool(omit)),
                              *(f'{x:.4f}' for x in errors)])


if __name__ == '__main__':
    main()
