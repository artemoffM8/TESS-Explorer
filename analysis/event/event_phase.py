"""TIC 311699919. Separate velocity and eclipse fits from local tables."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent


def read_inputs():
    def read(name):
        with (HERE.parent / (name + '.csv')).open(encoding='utf-8-sig', newline='') as f:
            return list(csv.DictReader(f))

    events = [r for r in read('clock/input/events') if r['secondary'] == '0' and r['good'] == '1']
    sectors = [r for r in read('clock/input/oc') if r['secondary'] == '0']
    rv = read('tests/input/blind_velocities')
    assert (len(events), len(sectors), len(rv)) == (80, 7, 35)
    assert len({r['block'] for r in rv}) == 27
    return events, sectors, rv, read('clock/input/orbits')[0]


def col(rows, field):
    return np.array([float(r[field]) for r in rows])


def save(name, rows):
    with (HERE/name).open('w', newline='') as fp:
        out = csv.DictWriter(fp, fieldnames=rows[0], lineterminator='\n')
        out.writeheader()
        for row in rows:
            out.writerow({k: f'{v:.7f}' if isinstance(v, (float, np.floating)) else v
                          for k, v in row.items()})


def wrap(deg):
    return (deg + 180.) % 360. - 180.


class Fit:
    def __init__(self, orbit):
        self.rate = 2*np.pi / (float(orbit['period'])*(1 - 1.550519768e-8))
        self.peri = float(orbit['tperi_btjd'])
        self.omega = np.radians(float(orbit['arg_periastron']))
        self.e = float(orbit['eccentricity'])
        self.c_scale = 86400/(299792.458*self.rate)

    def design(self, rows, series, weights):
        is_rv = series == 'rv'
        t = col(rows, 'btjd')
        mean_anomaly = self.rate*(t-self.peri)
        y = col(rows, {'rv':'v12', 'events':'shift_s', 'medians':'delta_s'}[series])
        if is_rv:
            phase = 2*np.pi*col(rows, 'phase')
            base = np.column_stack((np.ones_like(t), np.cos(phase), np.sin(phase)))
        else:
            base = np.column_stack((np.ones_like(t), col(rows, 'cycle')/1000))
        sigma = np.ones_like(y)
        if weights != 'equal':
            sigma = np.hypot(col(rows, 'err_s'), 12. if weights == 'floor12' else 0.)
        # For a circular orbit these last two coefficients are K cos(delta) and K sin(delta).
        u = mean_anomaly+self.omega
        pair = (np.cos(u), np.sin(u)) if is_rv else (
            self.c_scale*np.sin(u), -self.c_scale*np.cos(u))
        return np.column_stack((base, *pair))/sigma[:, None], y/sigma, mean_anomaly, sigma

    def fit(self, rows, series, weights='equal', eccentric=False):
        x, y, m, sig = self.design(rows, series, weights)
        coef, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
        if rank != x.shape[1]:
            raise ValueError('Rank-deficient design')
        a, b = coef[-2:]
        k = np.hypot(a, b)
        delta = np.arctan2(b, a)
        residual = y-x@coef
        jac = x.copy()
        jac[:, -2:] = x[:, -2:] @ np.array([[a/k, -b], [b/k, a]])
        if eccentric:
            e, omega = self.e, self.omega
            sq = np.sqrt(1-e*e)

            def residual_at(par):
                mm = m-par[-1]
                E = mm.copy()
                for _ in range(8):
                    E -= (E-e*np.sin(E)-mm)/(1-e*np.cos(E))
                if series == 'rv':
                    z = sq*(sq*np.cos(omega)*np.cos(E)-np.sin(omega)*np.sin(E))/(1-e*np.cos(E))
                else:
                    z = self.c_scale*sq*((np.cos(E)-e)*np.sin(omega)+sq*np.sin(E)*np.cos(omega))
                return y-x[:, :-2]@par[:-2]-par[-2]*z/sig

            sol = least_squares(residual_at, np.r_[coef[:-2], k, delta], x_scale='jac',
                                jac='3-point', ftol=1.e-13, xtol=1.e-13, gtol=1.e-13)
            if not sol.success or sol.x[-2] <= 0:
                raise RuntimeError(sol.message)
            k, delta = sol.x[-2:]
            residual, jac = sol.fun, sol.jac
        dof = len(y)-len(coef)
        ss = residual@residual
        scale = np.sqrt(ss/dof)
        if weights != 'equal':
            scale = max(1., scale)
        cov = np.linalg.inv(jac.T@jac)[-2:, -2:]*scale**2
        sk, sd = np.sqrt(np.diag(cov))
        return dict(model='eccentric' if eccentric else 'circular', series=series, n=len(y),
                    weights=weights, K_kms=k, sigma_K_kms=sk, epoch_lag_deg=np.degrees(delta),
                    sigma_epoch_deg=np.degrees(sd), corr_K_lag=cov[0, 1]/(sk*sd),
                    dof=dof, weighted_chi2=ss if weights != 'equal' else '', rescale=scale)

    def block_bootstrap(self, rv, reps=20000, seed=20261230):
        x, y, _, _ = self.design(rv, 'rv', 'equal')
        ids = col(rv, 'block')
        groups = [ids == b for b in np.unique(ids)]
        gram = np.array([x[g].T@x[g] for g in groups])
        rhs = np.array([x[g].T@y[g] for g in groups])
        rng = np.random.default_rng(seed)
        draws = rng.integers(0, len(groups), (reps, len(groups)))
        solutions = np.linalg.solve(gram[draws].sum(axis=1), rhs[draws].sum(axis=1)[..., None])
        a, b = solutions[:, -2:, 0].T
        return np.hypot(a, b).std(ddof=1), wrap(np.degrees(np.arctan2(b, a))).std(ddof=1)


def compare(timing, rv, method, et=None, er=None):
    if et is None:
        et = timing['sigma_K_kms'], timing['sigma_epoch_deg']
    if er is None:
        er = rv['sigma_K_kms'], rv['sigma_epoch_deg']
    kt, kr = timing['K_kms'], rv['K_kms']
    return dict(model=timing['model'], timing=timing['series'], weights=timing['weights'],
                uncertainty=method, n_rv=rv['n'], K_rv_kms=kr, sd_K_rv=er[0],
                K_timing_kms=kt, sd_K_timing=et[0], sd_rv_deg=er[1], sd_timing_deg=et[1],
                ratio=kt/kr, sd_ratio=np.hypot(et[0]/kt, er[0]/kr)*kt/kr,
                lag_timing_minus_rv_deg=wrap(timing['epoch_lag_deg']-rv['epoch_lag_deg']),
                sd_lag_deg=np.hypot(et[1], er[1]))


def main():
    events, sectors, rv, orbit = read_inputs()
    fit = Fit(orbit)
    spectra = [rv, [r for r in rv if int(r['clean'])]]
    bt = fit.block_bootstrap(rv)
    fits, contrasts, omissions = [], [], []
    for ecc in (False, True):
        velocity = [fit.fit(r, 'rv', eccentric=ecc) for r in spectra]
        fits.extend(velocity)
        for series, rows in (('events', events), ('medians', sectors)):
            for weights in ('floor12', 'reported', 'equal'):
                t = fit.fit(rows, series, weights, ecc)
                fits.append(t)
                if series == 'events' and weights == 'floor12' and not ecc:
                    assert abs(t['weighted_chi2']-151.164) < .001
                    assert abs(t['K_kms']-21.46875) < .0001
                    contrasts.append(compare(t, velocity[0], 'local + RV block bootstrap', er=bt))
                    for omit in sorted(set(int(r['sector']) for r in rows)):
                        subset = [r for r in rows if int(r['sector']) != omit]
                        tt = fit.fit(subset, series, weights)
                        omissions.append(dict(excluded_sector=omit, n_retained=len(subset),
                                              K_kms=tt['K_kms'], epoch_lag_deg=tt['epoch_lag_deg'],
                                              lag_timing_minus_rv_deg=wrap(tt['epoch_lag_deg']-velocity[0]['epoch_lag_deg'])))
                    loo = np.array([[r['K_kms'], r['epoch_lag_deg']] for r in omissions])
                    jk = loo.std(axis=0)*np.sqrt(len(loo)-1)
                    contrasts.append(compare(t, velocity[0], 'sector jackknife + RV block bootstrap', et=jk, er=bt))
                for v in velocity:
                    contrasts.append(compare(t, v, 'local + local'))
    save('event_fits.csv', fits)
    save('event_contrasts.csv', contrasts)
    save('event_omissions.csv', omissions)


if __name__ == '__main__':
    main()
