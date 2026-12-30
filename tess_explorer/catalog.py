"""Reader and static-site exporter. No network connection or scientific stack required."""
from __future__ import annotations

import base64
import csv
import gzip
import hashlib
from importlib.resources import files
import json
import math
from pathlib import Path
import struct

SNAPSHOT = "c26e489717957f77af8a8dd4050f8e3a4c9f14c1fafd2882718bcac3a32673b1"
GROUPS = ("all", "near", "outer", "review", "offset", "border", "uncertain", "missing")


def load():
    """Load the compressed, versioned subset and check the decompressed bytes."""
    blob = gzip.decompress(files("tess_explorer").joinpath("data/repeats.json.gz").read_bytes())
    if hashlib.sha256(blob).hexdigest() != SNAPSHOT:
        raise ValueError("Unexpected snapshot content")
    return json.loads(blob)


def select(rows, group="all"):
    """Subset by survey status. An outer candidate has a near map AND a long NSS period."""
    if group not in GROUPS:
        raise ValueError(f"Unknown group {group!r}")
    for r in rows:
        near = r["box_status"] == "near"
        if (group == "all" or group == (r["box_status"] or "missing")
                or (group == "outer" and near and r["long_orbit"] == "1")
                or (group == "review" and r["review"] == "1")):
            yield r


def decode(encoded):
    """Extract 96 quantized relative-flux medians in percent. Missing bins map to None."""
    step, *samples = struct.unpack("<f96b", base64.b64decode(encoded, validate=True))
    return [None if v == -128 else v * step / 10 for v in samples]


def summary(data):
    counts = data["survey"]
    return {"screened": counts["total"],
            **{group: sum(1 for _ in select(data["rows"], group)) for group in GROUPS}}


def check(data):
    rows = data["rows"]
    if {r["tic"] for r in select(rows, "review")} - {r["tic"] for r in select(rows, "outer")}:
        raise ValueError("Invalid review subset")
    if len(set(r["tic"] for r in rows)) != len(rows):
        raise ValueError("Duplicate TIC")
    if summary(data) != dict(screened=1000000, all=5649, near=1443, outer=151,
                             review=20, offset=2828, border=136, uncertain=1237, missing=5):
        raise ValueError("Inconsistent counts")
    for row in rows:
        ok = (row["tic"].isdigit() and row["sector"] != row["sector2"]
              and float(row["period"]) > 0 and float(row["period2"]) > 0
              and bool(row["map"]) == bool(row["box_status"])
              and len(row["profiles"]) == 2)
        if row["map"]:
            ok &= len(row["map"]["a"]) == 9 and all(len(line)==9 for line in row["map"]["a"])
        for curve in row["profiles"]:
            ok &= all(v is None or math.isfinite(v) for v in decode(curve))
        if not ok:
            raise ValueError(f"Bad record for TIC {row['tic']}")


def fields(row):
    return {key: value for key, value in row.items() if key not in {"map", "profiles"}}


def export(rows, stream):
    records = [fields(row) for row in rows]
    if records:
        writer = csv.DictWriter(stream, fieldnames=records[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def html(data):
    template = files("tess_explorer").joinpath("atlas.html").read_text(encoding="utf-8")
    bundle = json.dumps(data, ensure_ascii=True, separators=(",", ":"), allow_nan=False)
    return template.replace("/*SNAPSHOT*/", bundle.replace("<", r"\u003c"))
