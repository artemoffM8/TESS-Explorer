"""Audit an existing million-target results/stars.csv. Read-only, standard library."""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path

from review import SNAPSHOT, long_period

CUT = 6.056901320402092


def census(path):
    counts = Counter()
    groups = {}
    seen, repeats = set(), set()
    with path.open(newline="", encoding="utf-8") as file:
        for r in csv.DictReader(file):
            tic = int(r["tic"])
            if tic in seen:
                raise ValueError(f"Duplicate primary TIC {tic}")
            seen.add(tic)
            passed = float(r["score"]) >= CUT and int(r["dips"]) >= 2
            strong = passed and float(r["snr"]) >= 9 and int(r["n_repeated"]) >= 3
            extra = bool(r["sector2"])
            if extra and (not strong or r["sector2"] == r["sector"]):
                raise ValueError(f"Unexpected repeat sector for TIC {tic}")
            match = extra and abs(float(r["period2"]) / float(r["period"]) - 1) < .01
            again = match and r["pass2"] == "1"
            strict = again and 0 <= float(r["phase_h"]) < 1
            near = strict and r["box_status"] == "near"
            long = strict and long_period(r)
            checks = dict(passed=passed, strong=strong, match=match, strict=strict, long_orbit=long)
            for name, value in checks.items():
                if int(r[name] or 0) != value:
                    raise ValueError(f"{name} disagrees for TIC {tic}")
            if strict:
                repeats.add(str(tic))
            stats = dict(total=1, **checks, extra=extra, again=again, near=near,
                         near_long=long and near, ls_stable=int(r["ls_stable"]),
                         sap_pass=int(r["sap_pass"]), n=int(r["n"]))
            counts.update(stats)
            groups.setdefault(r["split"], Counter()).update(stats)
    snapshot = json.loads(gzip.decompress(SNAPSHOT.read_bytes()))
    if repeats != {r["tic"] for r in snapshot["rows"]}:
        raise ValueError("Strict repeat IDs differ from the packed snapshot")
    for key, value in counts.items():
        if snapshot["survey"][key] != value:
            raise ValueError(f"Disagreement for {key}")
    return {"all": counts, "by_split": groups}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stars", type=Path, help="Local v0.5 results/stars.csv")
    print(json.dumps(census(parser.parse_args().stars), indent=2))
