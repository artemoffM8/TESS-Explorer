"""Black-box checks with site packages disabled, including the HTML artefact."""
import csv
from io import StringIO
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import unittest

import tess_explorer
from tess_explorer import catalog

ROOT = Path(__file__).resolve().parents[1]
COUNTS = dict(screened=1_000_000, all=5649, near=1443, outer=151, review=20,
              offset=2828, border=136, uncertain=1237, missing=5)


def snapshot_in(page):
    # Parse one JS literal as JSON without executing the HTML or trusting its text.
    start = page.index("const data=") + len("const data=")
    payload, end = json.JSONDecoder().raw_decode(page, start)
    if page[end] != ";":
        raise AssertionError("Expected the embedded JSON assignment to end with ';'")
    return payload


class CommandLineTests(unittest.TestCase):
    def cli(self, *args, status=0):
        result = subprocess.run(
            [sys.executable, "-B", "-S", "-X", "utf8", "-m", "tess_explorer", *args],
            cwd=ROOT, timeout=60, encoding="utf-8", capture_output=True,
        )
        self.assertEqual(result.returncode, status, result.stderr)
        if status:
            self.assertEqual(result.stdout, "")
            self.assertNotIn("Traceback", result.stderr)
            return result.stderr
        return result.stdout

    def test_version_and_packaging_agree(self):
        project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
        self.assertEqual(self.cli("--version").strip(), tess_explorer.__version__)
        self.assertEqual(project["version"], tess_explorer.__version__)

    def test_check_and_stats_json(self):
        for command in ("check", "stats"):
            self.assertEqual(json.loads(self.cli(command)), COUNTS)

    def test_lookup_preserves_full_gaia_id_and_profiles(self):
        short = json.loads(self.cli("show", "311699919"))
        self.assertEqual(short["gaia_dr4"], "5776922950917344640")
        self.assertEqual([short["sector"], short["sector2"]], ["13", "12"])
        self.assertNotIn("profiles", short)
        full = json.loads(self.cli("show", "311699919", "--full"))
        image = full.pop("map")
        self.assertEqual([len(line) for line in image["a"]], [9] * 9)
        profiles = full.pop("profile_percent")
        self.assertEqual(full, short)
        self.assertEqual(list(map(len, profiles)), [96, 96])
        for curve, minimum in zip(profiles, (-2.7985, -2.9073), strict=True):
            self.assertAlmostEqual(min(x for x in curve if x is not None), minimum, places=4)

    def test_missing_map_is_null_and_has_two_profiles(self):
        record = json.loads(self.cli("show", "290526466", "--full"))
        self.assertIsNone(record["map"])
        self.assertEqual(record["box_status"], "")
        self.assertEqual(len(record["profile_percent"]), 2)

    def test_invalid_queries(self):
        self.assertIn("TIC not found", self.cli("show", "0", status=2))
        self.assertIn("--group", self.cli("export", "--group", "invalid", status=2))

    def test_export_all_and_subset(self):
        records = list(csv.DictReader(StringIO(self.cli("export"))))
        self.assertEqual(len(records), COUNTS["all"])
        self.assertNotIn("map", records[0])
        self.assertNotIn("profiles", records[0])
        expected = [r for r in records if r["review"] == "1"]
        group = list(csv.DictReader(StringIO(self.cli("export", "--group", "review"))))
        self.assertEqual(len(group), COUNTS["review"])
        self.assertEqual(group, expected)
        self.assertTrue(all(r["box_status"] == "near" and r["long_orbit"] == "1" for r in group))

    def test_atlas_round_trip_and_overwrite_guard(self):
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work)
            out = folder / "test atlas.html"
            out.write_text("existing", encoding="utf-8")
            self.cli("atlas", out, status=2)
            self.assertEqual(out.read_text(encoding="utf-8"), "existing")
            self.assertEqual(Path(self.cli("atlas", out, "--force").strip()), out.resolve())
            html = out.read_text(encoding="utf-8")
            self.assertNotIn("/*SNAPSHOT*/", html)
            self.assertNotRegex(html.lower(), r"<script[^>]+\bsrc\s*=")
            self.assertEqual(snapshot_in(html), catalog.load())
            invalid = folder / "report.csv"
            self.cli("atlas", invalid, "--force", status=2)
            self.assertFalse(invalid.exists())

    def test_html_safe_json_embedding(self):
        sample = {"label": "</script><b>Catalogue</b>\n\u2028", "rows": []}
        page = catalog.html(sample)
        self.assertNotIn("</script><b>", page)
        self.assertEqual(snapshot_in(page), sample)
        with self.assertRaises(ValueError):
            catalog.html({"value": float("nan")})
