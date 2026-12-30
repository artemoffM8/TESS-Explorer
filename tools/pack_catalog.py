"""Derive the small strict-repeat snapshot from a local TESS Explorer 0.5 results directory."""
from pathlib import Path
import argparse
import csv
import gzip
import json
import struct
import hashlib


def build(src, target):
    def read(name):
        with (src / name).open(encoding="utf-8", newline="") as stream:
            return list(csv.DictReader(stream))

    atlas = json.loads((src / "atlas.json").read_bytes())
    outer = {r["tic"]: r for r in read("outer.csv")}
    stars = read("repeats.csv")
    order = {str(int(row[0])): i for i, row in enumerate(
        struct.iter_unpack("<d28x", (src / "index.bin").read_bytes()))}
    if len(order) != 1_000_000 or len(stars) != 5649:
        raise ValueError("Expected the frozen million-target survey")
    need = {order[s["tic"]] for s in stars}
    folds = {}
    with (src / "chunks.html").open("rb") as stream:
        for i, line in enumerate(stream):
            chunk = line.split(b">", 1)[1].split(b"<", 1)[0][37336:]
            if len(chunk) != 272000:
                raise ValueError("Missing or short profile chunk")
            for j in range(1000):
                if 1000*i + j in need:
                    folds[1000*i + j] = chunk[272*j:272*j+136].decode("ascii")
    records = []
    for r in stars:
        key = r["tic"]
        if r["strict"] != "1":
            raise ValueError("Expected a strict repeat")
        row = {k: r[k] for k in ("tic", "sector", "sector2", "period", "period2",
            "ra", "dec", "tmag", "phase_h", "snr", "gaia_dr4", "box_status",
            "box_offset_px", "dr4_nss_type", "dr4_nss_period", "catalogs",
            "long_orbit", "map_sector", "url")}
        row["review"] = outer.get(key, {}).get("review", "0")
        row["profiles"] = [folds[order[key]], atlas["other"][key][3]]
        image = next((x for x in atlas["maps"].get(key, [])
                      if x["m"] == "box" and str(x["s"]) == r["map_sector"]), None)
        row["map"] = None if not image else {k: image[k] for k in ("tx","ty","x","y","a")}
        records.append(row)
    data = {"survey": atlas["counts"], "rows": records}
    blob = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",",":")).encode()
    target.write_bytes(gzip.compress(blob, compresslevel=8, mtime=0))
    print(len(stars), "strict repeats, SHA-256 of JSON", hashlib.sha256(blob).hexdigest())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("results", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    build(args.results, args.output)
