"""Recompute the v0.5 manual-review gates from archived measurements, offline."""
import argparse
from collections import Counter
import csv
import gzip
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SNAPSHOT = HERE.parents[1] / "tess_explorer" / "data" / "repeats.json.gz"
SECTORS = HERE / "minima.csv"
FIELDS = ["b_phase"] + [
    f"{which}_{value}" for which in ("a", "b")
    for value in ("n", "dips", "depth_ppt", "se_ppt", "det_ppt")
]


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream)


def long_period(r):
    kind = r["dr4_nss_type"]
    return bool(kind and "EclipsingBinary" not in kind
                and float(r["dr4_nss_period"] or 0.) > max(30., 10 * float(r["period"])))


def extract(root):
    """Project the original v0.5 intermediate tables onto the fields used below."""
    selected = {r["tic"]: r for r in rows(root / "results/repeats.csv")
                if r["box_status"] == "near" and long_period(r)}
    for item in rows(root / "unclip/sectors_1m.csv"):
        tic = item["tic"]
        if tic in selected:
            row = selected[tic]
            yield {"tic": tic, "sector": item["sector"], "role": item["role"],
                   "gaia_sep_arcsec": row["gaia_sep_arcsec"],
                   "dr4_nss_period_error": row["dr4_nss_period_error"],
                   **{key: item[key] for key in FIELDS}}


def minimum(row, side):
    """Original unclip/measure.py threshold on local event summaries."""
    n = int(row[f"{side}_n"])
    hits = int(row[f"{side}_dips"])
    if n < 3 or hits < max(3, .65 * n):
        return None
    depth, err, detrended = (float(row[f"{side}_{k}_ppt"]) for k in ("depth", "se", "det"))
    if depth < 5 * err or detrended < .4 * depth:
        return None
    return depth, err, detrended


def wins(x, y):
    return (x[0] > 1.3 * y[0] and x[2] > 1.2 * y[2]
            and x[0] - y[0] > 3 * math.hypot(x[1], y[1]))


def order(row):
    a, b = minimum(row, "a"), minimum(row, "b")
    if a is None or b is None:
        return "unclear"
    return "B" if wins(b, a) else "A" if wins(a, b) else "similar"


def rules(r, main, other):
    if (main["sector"], other["sector"]) != (r["sector"], r["sector2"]):
        raise ValueError(f"Different sectors for TIC {r['tic']}")
    for key in ("dr4_nss_period_error", "gaia_sep_arcsec"):
        if main[key] != other[key]:
            raise ValueError(f"Inconsistent crossmatch for TIC {r['tic']}")
    a, b = order(main), order(other)
    return {
        "Orbital": r["dr4_nss_type"] == "Orbital",
        "separation": float(main["gaia_sep_arcsec"] or "inf") < 1,
        "precision": float(main["dr4_nss_period_error"] or "inf") / float(r["dr4_nss_period"]) < .2,
        "two_minima": "unclear" not in (a, b),
        "depth_order": a == b and a in ("A", "B"),
        "phase": abs(float(main["b_phase"] or -2) - float(other["b_phase"] or 2)) < .05,
    }


def run(snapshot, measurements):
    index = {(r["tic"], r["role"]): r for r in measurements}
    if len(index) != len(measurements):
        raise ValueError("Repeated measurements for a TIC and role")
    strict = snapshot["rows"]
    if len({r["tic"] for r in strict}) != 5649 or len(strict) != 5649:
        raise ValueError("Expected 5,649 distinct strict repeats")
    counts = Counter(strict=len(strict))
    chosen = set()
    for r in strict:
        tic = r["tic"]
        if (r["sector"] == r["sector2"] or abs(float(r["period2"]) / float(r["period"]) - 1) >= .01
                or not 0 <= float(r["phase_h"]) < 1):
            raise ValueError(f"Inconsistent period or phase for TIC {tic}")
        long = long_period(r)
        if long != (r["long_orbit"] == "1"):
            raise ValueError(f"Long-period flag differs for TIC {tic}")
        counts["near"] += r["box_status"] == "near"
        counts["long_period"] += long
        if not (long and r["box_status"] == "near"):
            continue
        counts["near_long"] += 1
        main = index.pop((tic, "main"))
        extra = index.pop((tic, "extra"))
        cuts = rules(r, main, extra)
        keep = True
        for key, passes in cuts.items():
            keep = keep and passes
            counts[key] += keep
        if keep:
            chosen.add(tic)
    expected = {r["tic"] for r in strict if r["review"] == "1"}
    if index or len(chosen) != 20 or chosen != expected:
        raise ValueError(f"Review selection differs: {sorted(chosen ^ expected)}")
    if (counts["near"], counts["long_period"], counts["near_long"]) != (1443, 520, 151):
        raise ValueError("Unexpected parent counts")
    return {"counts": dict(counts), "review_tics": sorted(chosen, key=int)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", type=Path, help="Local v0.5 root with results/ and unclip/")
    parser.add_argument("--extract", action="store_true", help="Write the projected CSV to stdout")
    args = parser.parse_args()
    if args.extract and args.original is None:
        parser.error("--extract requires --original")
    data = list(extract(args.original)) if args.original else list(rows(SECTORS))
    snapshot = json.loads(gzip.decompress(SNAPSHOT.read_bytes()))
    result = run(snapshot, data)
    if args.extract:
        out = csv.DictWriter(sys.stdout, list(data[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(data)
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
