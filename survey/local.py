"""Screen one local 30-minute QLP FITS file and optionally test a second sector."""
import argparse
import hashlib
from io import BytesIO
import json
from pathlib import Path

from astropy.io import fits

from . import pixels, prepare, search


def unpack(blob):
    with fits.open(BytesIO(blob), memmap=False) as hd:
        h = hd[0].header
        cadence = round(hd[1].header["TIMEDEL"] * 86400)
        if cadence not in (600, 1800) or "KSPSAP_FLUX" not in hd[1].columns.names:
            raise ValueError("This example accepts only 600 s or 1800 s KSPSAP QLP products")
        row = dict(tic=int(h["TICID"]), sector=int(h["SECTOR"]),
                   ra=float(h["RA_OBJ"]), dec=float(h["DEC_OBJ"]), cadence_s=cadence,
                   sha256=hashlib.sha256(blob).hexdigest())
    return row, prepare.read_qlp(blob, row)


def screen(primary, repeat=None, cutout=None):
    """Take FITS bytes and an optional TESScut ZIP. Return plain JSON-compatible data."""
    row, data = unpack(primary)
    if row["cadence_s"] != 1800:
        raise ValueError("The primary sector must have 1800 s cadence")
    if cutout is not None and repeat is None:
        raise ValueError("A repeat sector is required for the pixel gate")
    fit = search.primary_scan(prepare.residuals(data, "KSPSAP_FLUX", 1800),
                              prepare.residuals(data, "SAP_FLUX", 1800),
                              prepare.wave_residuals(data))
    result = dict(primary=row, measurements=fit)
    if repeat is not None:
        sec, other = unpack(repeat)
        if row["tic"] != sec["tic"] or row["sector"] == sec["sector"]:
            raise ValueError("Repeat data must be the same TIC in a different sector")
        result["repeat"] = sec
        if fit["strong"]:
            t, d = prepare.residuals(other, "KSPSAP_FLUX", sec["cadence_s"])
            fit.update(search.compare(fit, (t, search.boxes(t, d))))
    if cutout is not None and fit.get("pixel_queue"):
        blocks = prepare.image_blocks(data, cutout, row, fit)
        fit.update(pixels.locate(row["tic"], row["sector"], blocks))
        result["cutout_sha256"] = hashlib.sha256(cutout).hexdigest()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primary", type=Path)
    parser.add_argument("--repeat", type=Path, help="Another KSPSAP sector at 1800 or 600 s")
    parser.add_argument("--cutout", type=Path, help="9 by 9 TESScut ZIP for the primary sector")
    args = parser.parse_args()
    result = screen(args.primary.read_bytes(),
                    args.repeat.read_bytes() if args.repeat else None,
                    args.cutout.read_bytes() if args.cutout else None)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
