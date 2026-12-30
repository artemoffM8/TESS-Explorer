"""Replay a small TESS Explorer survey selection and check the original results."""
import argparse
import json
from math import isclose
from pathlib import Path

import numpy as np

from . import pixels, search

EXAMPLE = Path(__file__).parent / "example"


def series(data, key):
    valid = np.isfinite(data[key])
    return data["btjd"][valid], data[key][valid]


def run(case, root):
    """Use only the prepared time series and event images, never the expected file."""
    tic = case["tic"]
    primary = np.genfromtxt(root / f"{tic}-primary.csv", delimiter=",", names=True)
    result = search.primary_scan(*(series(primary, k) for k in ("ksp", "sap", "wave_ppt")))
    if result["strong"] and "repeat" in case:
        repeat = np.genfromtxt(root / f"{tic}-repeat.csv", delimiter=",", names=True)
        t, d = series(repeat, "ksp")
        result.update(search.compare(result, (t, search.boxes(t, d))))
    if result.get("pixel_queue") and "cutout" in case:
        maps = json.loads((root / f"{tic}-maps.json").read_text())
        result.update(pixels.locate(tic, case["primary"]["sector"], maps))
    return result


def differences(expected, observed):
    """Check all saved decisions and measurements, including missing stages."""
    errors = []
    for key in sorted(set(expected) | set(observed)):
        ref = expected.get(key)
        new = observed.get(key)
        if key in expected and key in observed:
            if isinstance(new, int) or isinstance(ref, str) or new is None:
                if new == ref:
                    continue
            elif key in ("period", "sap_period", "blind_period", "epoch_btjd", "blind_epoch_btjd"):
                if isclose(new, ref, rel_tol=0., abs_tol=2e-7):
                    continue
            elif isclose(new, ref, rel_tol=2e-5, abs_tol=2e-7):
                continue
        errors.append(f"{key}: expected {ref!r}, obtained {new!r}")
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    cases = json.loads((EXAMPLE / "manifest.json").read_text())
    parser.add_argument("--tic", type=int, choices=[r["tic"] for r in cases])
    parser.add_argument("--check", action="store_true", help="Compare with the archived run")
    parser.add_argument("--json", action="store_true", help="Write full measurements to stdout")
    parser.add_argument("--data", type=Path, default=EXAMPLE, help="Override the prepared data folder")
    args = parser.parse_args()
    outputs = {}
    for case in cases:
        key = str(case["tic"])
        if args.tic and case["tic"] != args.tic:
            continue
        outputs[key] = run(case, args.data)
    if args.check:
        reference = json.loads((EXAMPLE / "expected.json").read_text())
        errors = [f"TIC {key} {err}" for key, result in outputs.items()
                  for err in differences(reference[key], result)]
        if errors:
            raise SystemExit("\n".join(errors))
    if args.json:
        print(json.dumps(outputs, indent=2, allow_nan=False))
    else:
        print("TIC          BLS (d)  strong    repeat (d)   phase (h)   pixels    offset (px)")
        for tic, r in outputs.items():
            p2 = f"{r['blind_period']:.6f}" if "blind_period" in r else "-"
            phase = f"{r['phase_offset_h']:.3f}" if r.get("phase_offset_h") is not None else "-"
            offset = f"{r['offset_px']:.3f}" if "offset_px" in r else "-"
            print(f"{tic:<10} {r['period']:9.6f}  {r['strong']:>6}    {p2:>10}   {phase:>9}"
                  f"   {r.get('status', '-'):8}  {offset:>8}")
        if args.check:
            print(f"Verified {sum(map(len, outputs.values()))} fields for {len(outputs)} targets.")


if __name__ == "__main__":
    main()
