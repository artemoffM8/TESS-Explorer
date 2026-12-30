"""Integrity, units and selection contracts for the frozen repeat catalogue."""
import base64
import binascii
import csv
import gzip
from io import StringIO
import math
from pathlib import Path
import struct
import tempfile
import unittest
from unittest.mock import patch

from tess_explorer import catalog


class SnapshotTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.snapshot = catalog.load()
        cls.rows = cls.snapshot["rows"]
        cls.by_tic = {row["tic"]: row for row in cls.rows}

    def test_digest_fails_closed_even_for_valid_json(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "data").mkdir()
            (root / "data" / "repeats.json.gz").write_bytes(gzip.compress(b'{"rows":[]}'))
            with patch.object(catalog, "files", return_value=root):
                with self.assertRaisesRegex(ValueError, "snapshot"):
                    catalog.load()

    def test_groups_and_unique_identifiers(self):
        catalog.check(self.snapshot)
        self.assertEqual(len(self.rows), len(self.by_tic))
        ids = {g: {r["tic"] for r in catalog.select(self.rows, g)} for g in catalog.GROUPS}
        self.assertLess(ids["review"], ids["outer"])
        self.assertEqual(ids["outer"], {tic for tic in ids["near"]
                                        if self.by_tic[tic]["long_orbit"] == "1"})
        self.assertIn("311699919", ids["review"])
        statuses = [ids[k] for k in ("near", "offset", "uncertain", "border", "missing")]
        self.assertEqual(set.union(*statuses), ids["all"])
        self.assertEqual(sum(map(len, statuses)), len(ids["all"]))
        with self.assertRaises(ValueError):
            list(catalog.select(self.rows, "unrecognised"))

    def test_repeat_and_map_invariants(self):
        for row in self.rows:
            tic = row["tic"]
            self.assertLessEqual(abs(float(row["period2"]) / float(row["period"]) - 1), .01, tic)
            self.assertTrue(0 <= float(row["phase_h"]) < 1, tic)
            self.assertNotEqual(row["sector"], row["sector2"], tic)
            if row["map"] is None:
                self.assertEqual(row["box_offset_px"], "", tic)
                self.assertEqual(row["map_sector"], "", tic)
                continue
            self.assertIn(row["map_sector"], (row["sector"], row["sector2"]), tic)
            image = row["map"]
            self.assertTrue(all(math.isfinite(x) for line in image["a"] for x in line), tic)
            measured = math.hypot(image["tx"] - image["x"], image["ty"] - image["y"])
            self.assertAlmostEqual(measured, float(row["box_offset_px"]), delta=1e-6, msg=tic)

    def test_malformed_snapshot_rejected(self):
        first, *rest = self.rows
        for changes in ({"tic": rest[0]["tic"]}, {"period": "0"},
                        {"sector2": first["sector"]}, {"map": None},
                        {"map": dict(first["map"], a=[[0] * 8] * 9)},
                        {"profiles": first["profiles"][:1]}):
            with self.subTest(fields=list(changes)):
                bad = dict(self.snapshot, rows=[dict(first, **changes), *rest])
                with self.assertRaises(ValueError):
                    catalog.check(bad)

    def test_no_export_changes_or_truncates_source_identifiers(self):
        source = self.by_tic["311699919"]
        row = dict(source, catalogs='Label, with "quotes"')
        stream = StringIO()
        catalog.export(iter([row]), stream)
        self.assertEqual(list(csv.DictReader(StringIO(stream.getvalue()))), [catalog.fields(row)])
        self.assertIn("map", source)
        self.assertIn("profiles", source)


class ProfileTests(unittest.TestCase):
    def test_little_endian_float_signed_bins_and_missing_data(self):
        # A step of 0.25 ppt is 0.025 percent per integer count.
        raw = struct.pack("<f", .25) + bytes([128, 129, 246, 0, 10, 127] + [0] * 90)
        values = catalog.decode(base64.b64encode(raw).decode("ascii"))
        self.assertEqual(len(values), 96)
        self.assertEqual(values[:6], [None, -3.175, -.25, 0, .25, 3.175])

    def test_invalid_base64_or_incomplete_profile(self):
        with self.assertRaises(binascii.Error):
            catalog.decode("?")
        with self.assertRaises(struct.error):
            catalog.decode("AAAA")
