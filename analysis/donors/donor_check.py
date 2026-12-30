"""Recompute the sign and amplitude controls from saved data using NumPy.

python donor_check.py > rerun.csv
Optional argument: the original ltte_all_fits.csv from Zenodo.
"""
import csv
import hashlib
import sys
from pathlib import Path

import numpy as np


def parse(data, expected=None):
    if expected and hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("Unexpected data hash. Verify the file version and row order.")
    return list(csv.DictReader(data.decode("utf-8-sig").splitlines()))


def data_sources(original):
    def read(name, sha=None):
        folder = Path(__file__).resolve().parents[1] / "tests" / "input"
        return parse((folder / (name + ".csv")).read_bytes(), sha)
    sec = [r for r in read("oc") if r["secondary"] == "0"]
    rv = read("blind_velocities")
    seed = read("seeds")[0]
    orbit = read("orbits")[0]
    foreign = read("foreign", "2d19b5e5f4f7ac00cdbdae675b0e916ba8d9a5f33b7aec9049907e7ed0f9a53e")
    aux = parse(Path(__file__).with_name("scales.csv").read_bytes(),
                "b670f415ece5d137348b2c17b6bcb50652dd57881a069813b6ed7d6285815daa")
    if len(foreign) != len(aux):
        raise ValueError("Incomplete donor list")
    for row, fields in zip(foreign, aux):
        row.update(fields)
    if original:
        source = parse(Path(original).read_bytes(),
                       "e11779d960f72072bb36fe51068f49b1fb231d1dfb9d468ef7def53006218559")
        if len(foreign) != len(source) or not all(
                all(orig[k] == v for k, v in row.items())
                for row, orig in zip(foreign, source)):
            raise ValueError("Source and extracted columns differ")
    ids = {r["gaia_dr4_source_id"] for r in foreign}
    if len(ids) != len(foreign) or orbit["source_id"] in ids:
        raise ValueError("Expected distinct donors, excluding the target")
    return sec, rv, seed, orbit, foreign


def col(rows, name):
    return np.array([float(r[name]) for r in rows])


def projected(t, p, e, w, epoch, velocity=False):
    """Eccentric delay in units of a sin(i)/c or radial velocity in units of K."""
    mean = (2*np.pi*(t-epoch)/p) % (2*np.pi)
    lo, hi = np.zeros_like(mean), np.full_like(mean, 2*np.pi)
    for _ in range(55):
        u = 0.5*(lo+hi)
        above = u-e*np.sin(u) > mean
        lo, hi = np.where(above, lo, u), np.where(above, u, hi)
    f = np.sqrt(1-e*e)
    if velocity:
        return f*(f*np.cos(w)*np.cos(u)-np.sin(w)*np.sin(u))/(1-e*np.cos(u))
    return np.sin(w)*(np.cos(u)-e)+f*np.cos(w)*np.sin(u)


def held_score(sec, delays):
    y = col(sec, "delta_s") - np.atleast_2d(delays)
    x = np.column_stack((np.ones(len(sec)), col(sec, "cycle")/1000))
    groups = col(sec, "group")
    mse = []
    for group in np.unique(groups):
        hold = groups == group
        coef = np.linalg.lstsq(x[~hold], y[:, ~hold].T, rcond=None)[0]
        mse.append(np.mean((x[hold] @ coef-y[:, hold].T)**2, axis=0))
    return np.sqrt(np.mean(mse, axis=0))


def main(original=None):
    sec, rv, seed, orbit, donors = data_sources(original)
    p = float(orbit["period"])*(1-1.550519768e-8)
    e = float(orbit["eccentricity"])
    w = np.deg2rad(float(orbit["arg_periastron"]))
    tp = float(orbit["tperi_btjd"])
    t = col(sec, "btjd")
    tr = col(rv, "btjd")
    outer_v = projected(tr, p, e, w, tp, velocity=True)
    target = projected(t, p, e, w, tp)
    periods = col(donors, "P_out")
    subset = (periods >= 100) & (periods <= 1500)
    templates = projected(t, periods[:, None], col(donors, "e_out")[:, None],
                          np.deg2rad(col(donors, "omega_out_deg"))[:, None],
                          col(donors, "t_periastron_bjd")[:, None]-2457000.)
    native = 60*col(donors, "predicted_ltte_min")[:, None]
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["short_phase", "target_K_kms", "target_scale_s", "threshold_s",
                  "period_range_d", "control_scale", "n", "plus", "minus", "either",
                  "pct_plus", "pct_minus", "pct_either"])
    for label, phase in [("seed", (tr-float(seed["t0"]))/float(seed["p"])),
                         ("rv_file", col(rv, "phase"))]:
        x = np.column_stack((np.ones(len(rv)), np.cos(2*np.pi*phase),
                             np.sin(2*np.pi*phase), outer_v))
        k = np.linalg.lstsq(x, col(rv, "v12"), rcond=None)[0][-1]
        a = k*p*86400*np.sqrt(1-e**2)/(2*np.pi*299792.458)
        limit = held_score(sec, target*a)[0]
        for name, coeff in [("target", a), ("donor", native)]:
            plus = held_score(sec, templates*coeff) <= limit
            minus = held_score(sec, -templates*coeff) <= limit
            for window, mask in [("100-1500", subset), ("all", periods > 0)]:
                n = mask.sum()
                hits = [(mask & result).sum() for result in (plus, minus, plus | minus)]
                out.writerow([label, f"{k:.7f}", f"{a:.7f}", f"{limit:.7f}", window,
                              name, n, *hits, *(f"{100*j/n:.5f}" for j in hits)])


if __name__ == "__main__":
    main(*sys.argv[1:])
