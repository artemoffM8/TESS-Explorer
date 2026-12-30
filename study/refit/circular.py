"""Matched-complexity circular velocity-to-timing test. No astrometry fitted here."""
from pathlib import Path
import numpy as np
import csv

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = 299792.458  # km/s

def read(path):
    return np.genfromtxt(path, names=True, delimiter=",", encoding="utf-8")

def delay(t, period, a, b):
    # For v = a*cos(wt)+b*sin(wt) in km/s, positive for recession.
    w = 2*np.pi / period
    return (a*np.sin(w*t)-b*np.cos(w*t))*86400/(w*C)

def timing(y, cycle, group):
    X = np.column_stack((np.ones(len(y)), cycle/1e3))
    def residual(use):
        return y-X@np.linalg.lstsq(X[use],y[use],rcond=None)[0]
    scores = []
    for season in np.unique(group):
        held = group == season
        scores.append(np.mean(residual(~held)[held]**2))
    assert len(scores)==4
    return (np.sqrt(np.mean(residual(slice(None))**2)), np.sqrt(np.mean(scores)),
            *np.sqrt(scores))

def evaluate(seed=False):
    rv = read(HERE/"spectra"/"blind_velocities.csv")
    samples = (("all",rv),("clean",rv[rv["clean"]==1]))
    if seed:
        samples = [(tag,read(HERE/"spectra"/("seed_"+tag+".csv"))) for tag in ("all","clean")]
    oc = read(ROOT/"input"/"oc.csv")
    with (ROOT/"input"/"orbits.csv").open(newline="") as src:
        p = float(next(csv.DictReader(src))["period"])*(1-1.550519768e-8)
    for name, period in (("annual",365.25),("catalog",p)):
        for sample, r in samples:
            f, w = 2*np.pi*r["phase"], 2*np.pi*r["btjd"]/period
            X = np.column_stack((np.ones(len(r)),np.cos(f),np.sin(f),np.cos(w),np.sin(w)))
            beta = np.linalg.lstsq(X,r["v12"],rcond=None)[0]
            a,b = beta[-2:]
            rv_rms = np.sqrt(np.mean((r["v12"]-X@beta)**2))
            for series in (0,1):
                t = oc[oc["secondary"]==series]
                y = t["delta_s"]-delay(t["btjd"],period,a,b)
                yield (name, period, sample, series, len(r), a, b, np.hypot(a,b), rv_rms,
                       *timing(y,t["cycle"],t["group"]))

if __name__=="__main__":
    for seed, name in ((False,"circular.csv"),(True,"seed_test.csv")):
        with (ROOT/"results"/name).open("w",newline="") as dst:
            out = csv.writer(dst)
            out.writerow("model period sample series n_rv a b K rv_rms fit_s held_s first_s second_s third_s last_s".split())
            out.writerows(evaluate(seed))
