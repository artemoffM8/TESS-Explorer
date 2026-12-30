"""Re-create the derived example tables from user-supplied, local archive files."""
import argparse
import csv
import hashlib
from io import BytesIO
import json
from pathlib import Path
import zipfile

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import median_filter

from . import search
from .pixels import XX, YY

HERE = Path(__file__).parent
EXAMPLE = HERE / "example"


def checked_bytes(source, row):
    blob = (source / row["file"]).read_bytes()
    if hashlib.sha256(blob).hexdigest() != row["sha256"]:
        raise ValueError(f"Different archive bytes for {row['file']}")
    return blob


def read_qlp(blob, row):
    with fits.open(BytesIO(blob), memmap=False) as h:
        primary, lc = h[0].header, h[1]
        if (int(primary["TICID"]), int(primary["SECTOR"])) != (row["tic"], row["sector"]):
            raise ValueError("Wrong target or sector")
        if abs(lc.header["TIMEDEL"] * 86400 - row["cadence_s"]) >= 1:
            raise ValueError("Unexpected QLP cadence")
        names = ("TIME", "KSPSAP_FLUX", "SAP_FLUX", "QUALITY", "CADENCENO")
        return {k: lc.data[k].astype(np.int64 if k in names[3:] else float) for k in names}


def residuals(data, column, cadence):
    """Survey median high-pass per contiguous segment, before the 15-sigma clip."""
    t, y = data["TIME"], data[column]
    keep = np.isfinite(t) & np.isfinite(y) & ((data["QUALITY"] & 24319) == 0)
    t = t[keep]
    normalized = y[keep] / np.median(y[keep]) - 1
    d = normalized.copy()
    window = {1800: 37, 600: 109}[cadence]
    for r in np.split(np.arange(len(t)), np.flatnonzero(np.diff(t) > .10) + 1):
        size = min(window, (len(r) // 2) * 2 + 1)
        d[r] -= median_filter(normalized[r], size=size, mode="reflect")
    return t, d


def wave_residuals(data):
    t, y = data["TIME"], data["KSPSAP_FLUX"]
    use = np.isfinite(t) & np.isfinite(y) & (data["QUALITY"] == 0)
    t, y = t[use], y[use]
    med = np.median(y)
    sigma = 1.4826 * np.median(np.abs(y - med))
    if sigma > 0:
        keep = np.abs(y - med) <= 8 * sigma
        t, y = t[keep], y[keep]
    centered = t - (t.min() + t.max()) * .5
    return t, search.remove_trends(centered, (y / np.median(y) - 1) * 1000)


def write_curves(path, data, cadence, primary):
    series = {"ksp": residuals(data, "KSPSAP_FLUX", cadence)}
    if primary:
        series.update(sap=residuals(data, "SAP_FLUX", cadence), wave_ppt=wave_residuals(data))
    values = {}
    for key, (times, fluxes) in series.items():
        for t, f in zip(times, fluxes, strict=True):
            values.setdefault(t, {})[key] = float(f)
    with path.open("w", newline="", encoding="utf-8") as file:
        out = csv.DictWriter(file, ["btjd", *series], lineterminator="\n")
        out.writeheader()
        for t, row in sorted(values.items()):
            out.writerow(dict(btjd=float(t), **row))


def aligned(data, cutout_blob, row):
    """Align TESScut with QLP via relative spacecraft cadence and check offsets."""
    with zipfile.ZipFile(BytesIO(cutout_blob)) as archive:
        raw = archive.read(next(n for n in archive.namelist() if n.endswith("fits")))
    with fits.open(BytesIO(raw), memmap=False) as hd:
        if int(hd[0].header["SECTOR"]) != row["sector"]:
            raise ValueError("Wrong TESScut sector")
        pos = WCS(hd[2].header).all_world2pix([[row["ra"], row["dec"]]], 0)[0]
        if np.linalg.norm(pos - 4) >= 2:
            raise ValueError("Target too far from the cutout center")
        d = hd[1].data
        ts = d["TIME"].astype(float) - d["TIMECORR"].astype(float)
        step = round(hd[1].header["TIMEDEL"] * 86400) / 86400
        clock = (ts - ts[0]) / step
        qid = np.rint(clock).astype(np.int64)
        if not np.max(abs(clock - qid)) < .1:
            raise ValueError("Irregular spacecraft clock")
        qcad = data["CADENCENO"] - data["CADENCENO"][0]
        expected = int(np.rint((d["TIME"][0] - data["TIME"][0]) / step))
        score, _, shift = max((np.isin(qcad, qid + s).sum(), -abs(s - expected), s)
                              for s in range(expected - 4, expected + 5))
        if score < min(len(qcad), len(d)) * .995:
            raise ValueError("Not enough matching cadences")
        idx = np.minimum(len(qcad) - 1, np.searchsorted(qcad, qid + shift))
        matched = qcad[idx] == qid + shift
        if not np.max(abs(data["TIME"][idx] - d["TIME"])[matched]) < .25 * step:
            raise ValueError("Time mismatch")
        keep = (d["QUALITY"] == 0) & (data["QUALITY"][idx] == 0) & matched
        keep &= np.isfinite(data["KSPSAP_FLUX"][idx]) & np.isfinite(d["FLUX"]).all(axis=(1, 2))
        return data["TIME"][idx[keep]], d["FLUX"][keep].astype(float), pos


def image_blocks(data, cutout_blob, row, fit):
    t, cube, pos = aligned(data, cutout_blob, row)
    edge = (XX == 0) | (XX == 8) | (YY == 0) | (YY == 8)
    cube -= np.median(cube[:, edge], axis=1)[:, None, None]
    period, epoch, hours = (float(f"{fit[k]:.11g}") for k in ("period", "epoch_btjd", "duration_h"))
    cycle = np.rint((t - epoch) / period).astype(int)
    u = (t - epoch - cycle * period) / (hours / 24)
    blocks, alternate = [], []
    for k in np.unique(cycle):
        on = (cycle == k) & (abs(u) < .5)
        left = (cycle == k) & (u < -.75) & (u > -1.6)
        right = (cycle == k) & (u > .75) & (u < 1.6)
        if min(on.sum(), left.sum(), right.sum()) < 2:
            continue
        w = (np.median(u[on]) - np.median(u[left])) / (np.median(u[right]) - np.median(u[left]))
        diff = ((1 - w) * np.median(cube[left], axis=0) + w * np.median(cube[right], axis=0)
                - np.median(cube[on], axis=0))
        blocks.append(diff.tolist())
        alternate.append(.5 * (cube[left].mean(axis=0) + cube[right].mean(axis=0)) - cube[on].mean(axis=0))
    if not blocks:
        raise ValueError("No bracketed eclipse windows")
    return dict(target_xy=pos.tolist(), differences=blocks,
                alternative=np.median(alternate, axis=0).tolist())


def build(manifest, get_bytes, destination):
    for case in manifest:
        tic = case["tic"]
        first = case["primary"]
        data = read_qlp(get_bytes(first), first)
        write_curves(destination / f"{tic}-primary.csv", data, first["cadence_s"], True)
        if "repeat" in case:
            sec = case["repeat"]
            other = read_qlp(get_bytes(sec), sec)
            write_curves(destination / f"{tic}-repeat.csv", other, sec["cadence_s"], False)
        if "cutout" in case:
            row = case["cutout"]
            fit = search.boxes(*residuals(data, "KSPSAP_FLUX", first["cadence_s"]))
            maps = image_blocks(data, get_bytes(row), row, fit)
            (destination / f"{tic}-maps.json").write_text(json.dumps(maps, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Local files named as in example/manifest.json")
    parser.add_argument("output", type=Path, help="New directory for derived data")
    args = parser.parse_args()
    manifest = json.loads((EXAMPLE / "manifest.json").read_text())
    args.output.mkdir(parents=True, exist_ok=False)
    build(manifest, lambda row: checked_bytes(args.source, row), args.output)


if __name__ == "__main__":
    main()
