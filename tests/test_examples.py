"""Cross-check the four survey examples against the independently packaged snapshot."""
import csv
from importlib.resources import files
import json
import math
import unittest

from tess_explorer import catalog

EXAMPLES = files("survey").joinpath("example")


def read_json(name):
    return json.loads(EXAMPLES.joinpath(name).read_text(encoding="utf-8"))


class ExampleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = read_json("manifest.json")
        cls.expected = read_json("expected.json")

    def test_examples_are_distinct_and_document_all_inputs(self):
        self.assertEqual(len(self.cases), 4)
        self.assertEqual(set(self.expected), {"311699919", "4587519", "2763213", "24232134"})
        self.assertEqual({str(case["tic"]) for case in self.cases}, set(self.expected))
        fingerprints = set()
        for case in self.cases:
            for stage in ("primary", "repeat", "cutout"):
                if stage not in case:
                    continue
                product = case[stage]
                self.assertEqual(product["tic"], case["tic"])
                self.assertRegex(product["sha256"], r"^[0-9a-f]{64}$")
                self.assertTrue(product["url"].startswith("https://"))
                fingerprints.add(product["sha256"])
        self.assertEqual(len(fingerprints), 9)

    def test_prepared_time_series(self):
        for case in self.cases:
            for stage in ("primary", "repeat"):
                if stage not in case:
                    continue
                name = f"{case['tic']}-{stage}.csv"
                with self.subTest(file=name), EXAMPLES.joinpath(name).open(
                    encoding="utf-8", newline=""
                ) as stream:
                    data = csv.DictReader(stream)
                    fields = ["btjd", "ksp"]
                    if stage == "primary":
                        fields += ["sap", "wave_ppt"]
                    self.assertEqual(data.fieldnames, fields)
                    previous = -math.inf
                    n_flux = 0
                    for row in data:
                        epoch = float(row["btjd"])
                        self.assertTrue(math.isfinite(epoch) and previous < epoch)
                        previous = epoch
                        for key in fields[1:]:
                            if row[key]:
                                self.assertTrue(math.isfinite(float(row[key])))
                        n_flux += bool(row["ksp"])
                    self.assertGreater(n_flux, 100)
                    if stage == "primary":
                        self.assertEqual(n_flux, self.expected[str(case["tic"])]["bins"])

    def test_decisions_and_photometry_match_catalogue(self):
        records = {r["tic"]: r for r in catalog.load()["rows"]}
        self.assertEqual(set(self.expected).intersection(records), {"311699919", "4587519"})
        self.assertEqual(self.expected["24232134"]["strong"], 0)
        self.assertEqual(self.expected["2763213"]["period_match"], 1)
        self.assertEqual(self.expected["2763213"]["strict_phase"], 0)
        for case in self.cases:
            tic = str(case["tic"])
            expected = self.expected[tic]
            with self.subTest(tic=tic):
                self.assertEqual(bool(expected.get("pixel_queue")), tic in records)
                if tic not in records:
                    continue
                row = records[tic]
                self.assertEqual(row["url"], case["primary"]["url"])
                self.assertEqual(int(row["sector"]), case["primary"]["sector"])
                self.assertEqual(int(row["sector2"]), case["repeat"]["sector"])
                self.assertEqual(row["box_status"], expected["status"])
                for key, ref in [("period", "period"), ("period2", "blind_period"),
                                 ("phase_h", "phase_offset_h"), ("snr", "snr"),
                                 ("box_offset_px", "offset_px")]:
                    self.assertAlmostEqual(float(row[key]), expected[ref], delta=1e-8, msg=key)
                images = read_json(f"{tic}-maps.json")
                self.assertEqual(len(images["target_xy"]), 2)
                self.assertGreater(len(images["differences"]), 1)
                for image in [*images["differences"], images["alternative"]]:
                    self.assertEqual(list(map(len, image)), [9] * 9)
                    self.assertTrue(all(math.isfinite(x) for line in image for x in line))
