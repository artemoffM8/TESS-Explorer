"""Package the derived tables for the paper. Requires only the standard library."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

ROOT = Path(__file__).resolve().parents[1]
TABLES = {
    "control/data": "timing",
    "control/results": "timing20 calibration full20 seed20 trimmed periods scan windows late_frames qlp_test",
    "audit": "continuous_by_tic continuous_summary screen_sectors omitted_by_tic omitted_summary omitted_exclusions",
    "tests/results": "sectors conditional",
    "event": "event_contrasts",
    "season": "seasons",
    "clock/results": "remeasure templates",
    "schedule": "visits",
}


def make_bundle(path):
    contents = {"README.md": (ROOT / "docs/tables.md").read_bytes()}
    lines = io.StringIO(newline="")
    writer = csv.writer(lines)
    writer.writerow(["filename", "project_path", "rows", "sha256"])
    for folder, names in TABLES.items():
        for name in names.split():
            f = ROOT / "analysis" / folder / (name + ".csv")
            if f.name in contents:
                raise ValueError(f"Duplicate filename {f.name}")
            data = f.read_bytes()
            rows = list(csv.reader(io.StringIO(data.decode("utf-8-sig"), newline="")))
            if len(rows) < 2 or not all(len(r) == len(rows[0]) for r in rows):
                raise ValueError(f"Malformed table {name}")
            writer.writerow([f.name, f.relative_to(ROOT).as_posix(), len(rows) - 1,
                             hashlib.sha256(data).hexdigest()])
            contents[f.name] = data
    contents["SOURCES.csv"] = lines.getvalue().encode()
    with ZipFile(path, "x") as archive:
        for name, data in sorted(contents.items()):
            item = ZipInfo(f"TESS-Explorer-tables/{name}")
            item.create_system = 3
            item.external_attr = 0o100644 << 16
            archive.writestr(item, data, compress_type=ZIP_DEFLATED, compresslevel=9)
    print(f"Wrote {len(contents)-2} result tables and documentation to {path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="path for a new ZIP archive")
    make_bundle(parser.parse_args().destination)
