"""Recreate portable inputs from the local raw archive and TESS Explorer study."""
import argparse
import csv
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import shutil
import zipfile

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

TIC = "311699919"
HERE = Path(__file__).resolve().parent
DEST = HERE / "input"


def rows(path):
    with path.open(newline="") as src:
        return list(csv.DictReader(src))


def write(path, records):
    with path.open("w", newline="") as dst:
        f = csv.DictWriter(dst, fieldnames=list(records[0]))
        f.writeheader()
        f.writerows(records)


def source(root, row):
    p = root / row["path"]
    if sha256(p.read_bytes()).hexdigest() != row["sha256"]:
        raise ValueError(f"Bad input digest for {p.name}")
    return p


def vector_file(path):
    text = path.read_text()
    for key in ("TESS (spacecraft) (-95)", "Solar System Barycenter (0)",
                "ICRF", "KM-S", "GEOMETRIC cartesian states", "JDTDB"):
        assert key in text[:1450], key
    lines = text.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    data = np.array([[float(z.split(",")[i]) for i in [0, 2, 3, 4]] for z in lines])
    data[:, 0] -= 2457000.
    return data


def pack(root, study):
    DEST.mkdir(exist_ok=True)
    records = [r for r in rows(root / "pixels.csv") if r["tic"] == TIC]
    curves = {int(r["sector"]): r for r in rows(root / "qlp.csv")
              if r["tic"] == TIC and r["status"] == "ok"}
    manifest = []
    headers = []
    arrays = {}
    ranges = []
    for row in records:
        sector = int(row["sector"])
        if sector == 93:
            continue  # target outside the science area
        with zipfile.ZipFile(source(root, row)) as z:
            file = next(n for n in z.namelist() if n.endswith(".fits"))
            data = z.read(file)
        with fits.open(BytesIO(data), memmap=False) as hdus:
            header = hdus[1].header
            a = hdus[1].data
            keys = ("SECTOR CAMERA CCD FFI_TYPE DATA_REL RA_OBJ DEC_OBJ TIMESYS TIMEREF "
                    "BJDREFI BJDREFF TIMEUNIT TIMEPIXR TIMEDEL TFORM1 TFORM2 TUNIT1 TUNIT2")
            head = {k: header.get(k, "") for k in keys.split()}
            assert int(head["SECTOR"]) == sector
            ok = ((a["QUALITY"] == 0) & np.isfinite(a["TIME"] + a["TIMECORR"]) &
                  np.isfinite(a["FLUX"]).all(axis=(1, 2)))
            head.update(rows=len(a), accepted=int(ok.sum()))
            headers.append(head)
            time = a["TIME"][ok].astype(float)
            corr = a["TIMECORR"][ok].astype(float)
            ranges.append((time.min()-2, time.max()+2))
            arrays[f"time{sector}"] = time
            arrays[f"corr{sector}"] = corr
            p = WCS(hdus[2].header).all_world2pix([[head["RA_OBJ"], head["DEC_OBJ"]]], 0)[0]
            y, x = np.indices((9, 9))
            radius = np.hypot(x-p[0], y-p[1])
            flux = a["FLUX"][ok].astype(float)
            flux -= np.median(flux[:, radius > 4.1], axis=1)[:, None, None]
            signal = (flux*np.exp(-0.5*(radius/0.82)**2)).sum(axis=(1, 2))
            normalized = (signal / np.median(signal)).astype(np.float32)
            arrays[f"flux{sector}"] = normalized
            # Preserve the exact old post-correction coordinate for a numerical audit.
            with np.load(root / "tess" / "lc" / f"{TIC}-{sector}.npz") as lc:
                assert np.array_equal(normalized, lc["flux"][0])
                arrays[f"old{sector}"] = lc["time"]
        if sector in curves:
            with fits.open(source(root, curves[sector])) as q:
                assert q[0].header["TICID"] == int(TIC)
                qt = q[1].data["TIME"].astype(float)
                arrays[f"qlp{sector}"] = qt[np.isfinite(qt)]
        manifest.append(row)
    manifest.extend(curves.values())
    pieces = []
    for row in rows(root / "horizons.csv"):
        v = vector_file(source(root, row))
        keep = np.logical_or.reduce([(v[:, 0] >= lo) & (v[:, 0] <= hi) for lo, hi in ranges])
        if keep.any():
            pieces.append(v[keep])
            manifest.append(row)
    v = np.vstack(pieces)
    arrays["icrf"] = v[np.unique(v[:, 0], return_index=True)[1]]
    np.savez_compressed(DEST / "frames.npz", **arrays)
    write(DEST / "headers.csv", headers)
    write(DEST / "sources.csv", [{k: r[k] for k in ("path", "sha256", "url")} for r in manifest])
    for name in ("seeds", "orbits", "events", "oc"):
        shutil.copyfile(study / "input" / f"{name}.csv", DEST / f"{name}.csv")
    shutil.copyfile(study / "refit/spectra/blind_velocities.csv", DEST / "rv.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path, help="directory with raw/, tess/ and manifests")
    p.add_argument("study", type=Path, help="directory with input/ and refit/")
    args = p.parse_args()
    pack(args.archive, args.study)
