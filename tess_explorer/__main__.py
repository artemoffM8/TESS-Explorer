"""Explore the frozen TESS Explorer strict repeats."""
import argparse
import json
import sys
from pathlib import Path

from . import __version__, catalog


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("check", help="check the snapshot, counts, maps and profiles")
    commands.add_parser("stats", help="print counts as JSON")
    lookup = commands.add_parser("show", help="look up a TIC in the strict repeats")
    lookup.add_argument("tic", help="integer identifier without the TIC prefix")
    lookup.add_argument("--full", action="store_true", help="add map and decoded percent profiles")
    export = commands.add_parser("export", help="write a filtered CSV to stdout")
    export.add_argument("--group", choices=catalog.GROUPS, default="all")
    atlas = commands.add_parser("atlas", help="build a standalone HTML atlas")
    atlas.add_argument("path", nargs="?", type=Path, default=Path("atlas.html"))
    atlas.add_argument("--force", action="store_true", help="allow replacing an existing HTML file")
    args = parser.parse_args()
    data = catalog.load()
    if args.command == "atlas":
        if args.path.suffix.lower() not in {".html",".htm"}:
            parser.error("Choose an .html or .htm output path")
        try:
            with args.path.open("w" if args.force else "x", encoding="utf-8") as stream:
                stream.write(catalog.html(data))
        except OSError as exc:
            parser.error(str(exc))
        print(args.path.resolve())
    elif args.command == "export":
        catalog.export(catalog.select(data["rows"], args.group), sys.stdout)
    elif args.command == "show":
        row = next((r for r in data["rows"] if r["tic"] == args.tic), None)
        if row is None:
            parser.error("TIC not found in the 5,649 strict repeats")
        record = catalog.fields(row)
        if args.full:
            record["profile_percent"] = list(map(catalog.decode, row["profiles"]))
            record["map"] = row["map"]
        print(json.dumps(record, indent=2))
    else:
        if args.command == "check":
            catalog.check(data)
        print(json.dumps(catalog.summary(data), indent=2))


if __name__ == "__main__":
    main()
