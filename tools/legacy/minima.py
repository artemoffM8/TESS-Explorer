"""Recalculate the archived 151-target minimum measurements from optional local QLP FITS."""
import argparse
import csv
import hashlib
from io import BytesIO
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

from review import FIELDS, HERE, SECTORS, rows


def scatter(x):
    return max(1e-10, 1.4826 * np.median(abs(x - np.median(x))))


def series(blob, row):
    if hashlib.sha256(blob).hexdigest() != row["sha256"]:
        raise ValueError(f"Different FITS bytes for {row['tic']} sector {row['sector']}")
    with fits.open(BytesIO(blob), memmap=False) as hd:
        h, tab = hd[0].header, hd[1].data
        cadence = int(row["cadence_s"])
        if (int(h["TICID"]) != int(row["tic"]) or int(h["SECTOR"]) != int(row["sector"])
                or abs(float(hd[1].header["TIMEDEL"]) * 86400 - cadence) >= 1):
            raise ValueError("Wrong TIC, sector or cadence")
        t = tab["TIME"].astype(float)
        f = tab[row["flux"]].astype(float)
        mask = 24319 if cadence != 200 else 1073766143 | (1 << 29)
        valid = np.isfinite(t) & np.isfinite(f) & ((tab["QUALITY"] & mask) == 0)
        t, f = t[valid], f[valid]
        if cadence == 200:
            ids = tab["CADENCENO"][valid].astype(np.int64) // 3
            _, start, n = np.unique(ids, return_index=True, return_counts=True)
            start, n = start[n >= 2], n[n >= 2]
            ix = np.minimum(start[:, None] + np.arange(3), start[:, None] + n[:, None] - 1)
            t = (t[ix].sum(axis=1) - (n == 2) * t[ix[:, 2]]) / n
            f = np.where(n == 2, .5 * (f[ix[:, 0]] + f[ix[:, 1]]), np.median(f[ix], axis=1))
    y = f / np.median(f) - 1
    d = y.copy()
    for r in np.split(np.arange(len(t)), np.flatnonzero(np.diff(t) > .10) + 1):
        size = min(37 if cadence == 1800 else 109, (len(r) // 2) * 2 + 1)
        d[r] -= median_filter(y[r], size=size, mode="reflect")
    return t, y, d, scatter(d)


def centers(t, d, p, e, w):
    phase = ((t - e) / p) % 1
    order = np.argsort(phase)
    x = np.concatenate([phase[order] + k for k in (-1, 0, 1)])
    y = np.tile(d[order], 3)
    steps = int(np.ceil(8 * p / w))
    grid = np.arange(steps) / steps
    left = np.searchsorted(x, grid - .25 * w / p)
    count = np.searchsorted(x, grid + .25 * w / p) - left
    k = np.arange(max(count))
    vals = y[left[:, None] + k]
    vals[k[None, :] >= count[:, None]] = np.inf
    vals.sort(axis=1)
    j = np.arange(steps)
    score = .5 * (vals[j, count // 2] + vals[j, np.maximum(0, (count - 1) // 2)])
    dist = np.minimum(grid, 1 - grid)

    def peak(region, default):
        for lim in [max(5, int(.45 * len(t) * .5 * w / p)), 3, 1]:
            ok = region & (count >= lim)
            if ok.any():
                return float(grid[np.argmin(np.where(ok, score, np.inf))])
        return default

    a = peak(dist <= .45 * w / p, 0.)
    return (a + .5) % 1 - .5, peak(dist > max(1.7 * w / p, .08), .5)


def depth(t, y, d, p, e, w, sigma):
    delta = (t - e + .5 * p) % p - .5 * p
    core = abs(delta) <= .25 * w
    cycle = np.rint((t - e) / p).astype(int)
    local, det, noise = [], [], []
    for k in np.unique(cycle[core]):
        on = core & (cycle == k)
        left = (cycle == k) & (delta < -.85 * w) & (delta >= -1.6 * w)
        right = (cycle == k) & (delta > .85 * w) & (delta <= 1.6 * w)
        side = left | right
        if not (left.any() and right.any()) or side.sum() < 3:
            continue
        local.append(np.median(y[side]) - np.median(y[on]))
        det.append(-np.median(d[on]))
        noise.append(1 / on.sum() + 1 / side.sum())
    if not local:
        return [0, 0, "", "", ""]
    med = np.median(local)
    err = 1.2533 * max(scatter(np.array(local)), 1.2533 * sigma * np.sqrt(np.median(noise))) / np.sqrt(len(local))
    hits = sum(v > .35 * max(med, 0) for v in local)
    return [len(local), hits, med * 1000, err * 1000, np.median(det) * 1000]


def verify(get_bytes, tic=None):
    ref = {(r["tic"], r["role"]): r for r in rows(SECTORS) if tic is None or r["tic"] == tic}
    if not ref:
        raise ValueError("TIC is outside the 151-object subset")
    n = len(ref)
    for r in rows(HERE / "inputs.csv"):
        if tic is not None and r["tic"] != tic:
            continue
        target = ref.pop((r["tic"], r["role"]))
        t, y, d, sigma = series(get_bytes(r), r)
        p = float(r["period"])
        e = float(r["epoch_btjd"])
        w = float(r["duration_h"]) / 24
        a, b = centers(t, d, p, e, w)
        out = [b] + [v for phase in (a, b) for v in depth(t, y, d, p, e + phase * p, w, sigma)]
        for field, value in zip(FIELDS, out, strict=True):
            if str(value) == target[field]:
                continue
            if value == "" or target[field] == "" or not np.isclose(value, float(target[field]), rtol=1e-10, atol=1e-11):
                raise ValueError(f"Different {field} for TIC {r['tic']} in sector {r['sector']}")
    if ref:
        raise ValueError("Missing sector records")
    print(f"Verified {n} sector measurements from local FITS.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="FITS files with the basenames of the URLs in inputs.csv")
    parser.add_argument("--tic", help="Limit verification to one TIC")
    args = parser.parse_args()
    verify(lambda r: (args.directory / r["url"].split("/")[-1]).read_bytes(), args.tic)
