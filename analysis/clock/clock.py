"""Replay the clock-direction audit for TIC 311699919 on the bundled reductions."""
import argparse
import csv
from pathlib import Path

import numpy as np
from astropy.coordinates import get_body_barycentric, SkyCoord
from astropy import units as u
from astropy.time import Time
from scipy.interpolate import CubicSpline

from eclipse import remeasure

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "input"
DAY = 86400.
C = 299792.458  # km/s


def load(name):
    with (DATA / (name + ".csv")).open(newline="") as src:
        return list(csv.DictReader(src))


def write(out, name, rows):
    with (out / (name + ".csv")).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def array(rows, name):
    return np.array([float(r[name]) for r in rows])


def projected(body, time, direction):
    t = Time(2457000., time, format="jd", scale="tdb")
    vector = get_body_barycentric(body, t, ephemeris="builtin")
    return direction @ vector.xyz.to_value(u.km) / C


def orbit_template(times, orbit):
    t = Time(2457000., times, format="jd", scale="tdb").tcb.jd
    m = (t - float(orbit["ref_jd_tcb"]) - float(orbit["t_periastron"])) * (
        2*np.pi / float(orbit["period"]))
    e = float(orbit["eccentricity"])
    omega = np.deg2rad(float(orbit["arg_periastron"]))
    E = m + e*np.sin(m)
    for _ in range(10):
        E -= (E - e*np.sin(E) - m) / (1 - e*np.cos(E))
    x, y = np.cos(E) - e, np.sqrt(1-e*e)*np.sin(E)
    return float(orbit["a_ph_sini_light_s"]) * (x*np.sin(omega) + y*np.cos(omega))


def stats(prefix, values):
    return {f"{prefix}_{name}_s": v
            for name, v in zip(("min", "median", "max"), np.percentile(values, [0, 50, 100]))}


def extract(data, obs):
    out, rows, models = [], [], {}
    for h in load("headers"):
        s = int(h["SECTOR"])
        cad = round(float(h["TIMEDEL"]) * DAY)
        assert h["TIMESYS"] == "TDB" and h["TIMEREF"] == "SOLARSYSTEM"
        assert float(h["BJDREFI"]) + float(h["BJDREFF"]) == 2457000
        assert h["TIMEUNIT"] == h["TUNIT2"] == "d" and float(h["TIMEPIXR"]) == .5
        raw = data[f"time{s}"]
        ref = data[f"corr{s}"]
        base = raw - ref
        assert len(base) == int(h["accepted"])
        n = SkyCoord(float(h["RA_OBJ"]), float(h["DEC_OBJ"]), unit=u.deg,
                     frame="icrs").cartesian.xyz.value
        # The catalogue has 2 h sampling. Restrict each cubic spline to a local
        # run with two days of padding and forbid extrapolation across gaps.
        v = data["icrf"]
        v = v[(v[:, 0] > raw.min()-2) & (v[:, 0] < raw.max()+2)]
        assert np.allclose(np.diff(v[:, 0]), 1/12)
        spline = CubicSpline(v[:, 0], v[:, 1:]/C @ n, extrapolate=False)
        target = spline(base)
        geo = projected("earth", base, n)
        clock = base + target / DAY
        delta = target - ref*DAY
        assert np.all(np.isfinite(clock)) and np.all(np.diff(clock) > 0)
        mismatch = np.max(np.abs(clock-data[f"old{s}"])) * DAY
        assert mismatch < 1.e-6
        # Thin the ephemeris by half to test spline sensitivity, not accuracy.
        coarser = CubicSpline(v[::2, 0], v[::2, 1:]/C @ n, extrapolate=False)
        row = dict(sector=s, n=len(raw), cadence_s=cad, **stats("target", target),
                   **stats("archive", ref*DAY), **stats("change", delta),
                   **stats("geo_minus_tess", geo-target), replay_max_abs_s=mismatch,
                   step_4h_max_abs_s=np.max(np.abs(coarser(base)-target)),
                   qlp_n=0, qlp_min_s="", qlp_median_s="", qlp_max_s="")
        if f"qlp{s}" in data:
            t = data[f"qlp{s}"]
            right = np.minimum(np.searchsorted(t, clock), len(t)-1)
            left = np.maximum(0, right-1)
            ix = np.where(np.abs(t[right]-clock) > np.abs(t[left]-clock), left, right)
            diff = (t[ix]-clock)*DAY
            assert np.max(np.abs(diff)) < .45*cad and len(np.unique(ix)) == len(ix)
            row.update(qlp_n=len(diff), **stats("qlp", diff))
        out.append(row)
        for k, time in dict(target=clock, archive=raw, geocentre=base+geo/DAY,
                            removed=base, double=clock+target/DAY).items():
            models.setdefault(k, {})[s] = (time, data[f"flux{s}"], cad)

        # The trial templates are evaluated at the same median prediction
        # epochs as the published timing fit, separately for both minima.
        for point in (a for a in obs if int(a["sector"]) == s):
            t = float(point["btjd"])
            b = t
            for _ in range(3):
                b = t - float(spline(b))/DAY
            g = projected("earth", b, n)
            ref_s = np.interp(b, base, ref)*DAY
            star = float(spline(b))
            rows.append(dict(secondary=point["secondary"], sector=s, btjd=t,
                             cycle=point["cycle"], delta_s=point["delta_s"],
                             archive_s=ref_s, target_s=star, shift_s=star-ref_s,
                             geo_s=g, helio_s=g-projected("sun", b, n)))
    return out, rows, models


def fit(y, X):
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    return beta, y - X@beta


def rms(z):
    return np.sqrt(np.mean(z**2))


def score(y, X, season):
    _, residual = fit(y, X)
    held = []
    for group in np.unique(season):
        k = season != group
        beta, _ = fit(y[k], X[k])
        held.append(rms(y[~k]-X[~k]@beta))
    return rms(residual), rms(np.array(held))


def rv_template(t, period):
    # Circular velocity transfer with no tuning to the times. All 35 velocities.
    rv = load("rv")
    phase = 2*np.pi*array(rv, "phase")
    w = 2*np.pi/period
    q = w*array(rv, "btjd")
    design = np.c_[np.ones(len(rv)), np.cos(phase), np.sin(phase), np.cos(q), np.sin(q)]
    a, b = fit(array(rv, "v12"), design)[0][-2:]
    return (a*np.sin(w*t) - b*np.cos(w*t))*DAY/(w*C)


def run(folder):
    folder.mkdir(exist_ok=True, parents=True)
    ref = load("oc")
    orbit = load("orbits")[0]
    events = load("events")
    seed = load("seeds")[0]
    with np.load(DATA / "frames.npz", allow_pickle=False) as data:
        summary, rows, models = extract(data, ref)
    assert sum(r["n"] for r in summary) == 48714
    assert sum(r["qlp_n"] for r in summary) == 17523
    stats_rows, replay_rows, sector_rows = [], [], []
    for j in (0, 1):
        p = [r for r in rows if int(r["secondary"]) == j]
        obs = [r for r in ref if int(r["secondary"]) == j]
        assert [int(r["sector"]) for r in obs] == [r["sector"] for r in p]
        cycle = array(obs, "cycle")
        X = np.c_[np.ones(len(cycle)), cycle]
        t = array(obs, "btjd")
        y = array(obs, "delta_s")
        grp = array(obs, "group")
        gaia = orbit_template(t, orbit)
        np.testing.assert_allclose(fit(gaia, X)[1], array(obs, "gaia_s"), atol=1e-6)
        trials = dict(linear=None, target=array(p, "target_s"), geocentre=array(p, "geo_s"),
                      heliocentric_earth=array(p, "helio_s"), archive=array(p, "archive_s"),
                      target_minus_archive=array(p, "shift_s"), gaia=gaia)
        for name, values in trials.items():
            design = X if values is None else np.c_[X, values]
            beta, residual = fit(y, design)
            for r, z, g in zip(p, residual, gaia):
                r["gaia_s"] = g
                r[f"resid_{name}_s"] = z
            stats_rows.append(dict(secondary=j, template=name, offset_s=beta[0],
                                   slope_s_per_cycle=beta[1], k=beta[2] if len(beta)>2 else "",
                                   rms_s=rms(residual)))
        expected = {(int(a["sector"]), int(a["cycle"])): a for a in events
                    if int(a["secondary"]) == j}
        valid = {key for key, a in expected.items() if int(a["good"])}
        assert len(valid) == 80
        annual = rv_template(t, 365.25)
        catalog = rv_template(t, float(orbit["period"])*(1.-1.550519768e-8))
        for name, frames in models.items():
            # Rebuild windows and templates at each trial clock, then compare
            # only the original accepted event IDs so sampling is controlled.
            measurements = remeasure(seed, j, frames)
            kept = {key for key, (_, good) in measurements.items() if good}
            same = valid & set(measurements)
            if name == "target":
                assert kept == valid and set(measurements) == set(expected)
                assert max(abs(shift-float(expected[k]["shift_s"]))
                           for k, (shift, _) in measurements.items()) < .001
            medians, reference = [], []
            for r in p:
                s = r["sector"]
                keys = [k for k in same if k[0] == s]
                medians.append(np.median([measurements[k][0] for k in keys]))
                reference.append(np.median([float(expected[k]["shift_s"]) for k in keys]))
                sector_rows.append(dict(secondary=j, clock=name, sector=s, n=len(keys),
                                        passed=sum(k in kept for k in keys),
                                        trial_s=medians[-1], common_reference_s=reference[-1],
                                        change_s=medians[-1]-reference[-1]))
            z = np.asarray(medians)
            changes = z-reference
            design = np.c_[X, gaia]
            gaia_rms = rms(fit(z, design)[1])
            rms_a, held_a = score(z-annual, X, grp)
            rms_g, held_g = score(z-catalog, X, grp)
            replay_rows.append(dict(secondary=j, clock=name, common=len(same),
                                    passed_common=len(kept & same), max_abs_change_s=max(abs(changes)),
                                    gaia_fit_s=gaia_rms, annual_fit_s=rms_a, annual_held_s=held_a,
                                    catalog_fit_s=rms_g, catalog_held_s=held_g))
    write(folder, "cadences", summary)
    write(folder, "epochs", rows)
    write(folder, "templates", stats_rows)
    write(folder, "remeasure", replay_rows)
    write(folder, "changes", sector_rows)
    print("Verified 48,714 cadences, 17,523 QLP matches and 160 accepted event IDs.")
    for v in stats_rows:
        print(v["secondary"], v["template"], round(v["rms_s"], 4))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    run(parser.parse_args().out)
