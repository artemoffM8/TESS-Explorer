"""Cross-check the tabulated results with the Python standard library only."""
import csv
from pathlib import Path
import tomllib
import unittest

from tess_explorer import catalog

ROOT = Path(__file__).resolve().parents[1]
A = ROOT / "analysis"
RESULTS = A / "control/results"
TIC = "311699919"


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def indexed(path):
    allrows = rows(path)
    items = {r["tic"]:r for r in allrows}
    if len(items) != len(allrows):
        raise AssertionError(f"Duplicated system in {path}")
    return items


class PublicationChecks(unittest.TestCase):
    def test_release_metadata(self):
        project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
        self.assertIn({"name":"artemoffM8"}, project["authors"])
        self.assertEqual(project["license"], "MIT AND CC-BY-4.0")

    def test_source_membership_and_screen_sectors(self):
        entries = catalog.select(catalog.load()["rows"], "review")
        review = {r["tic"]: r for r in entries}
        systems = indexed(RESULTS / "timing20.csv")
        main = indexed(RESULTS / "comparison.csv")
        selection = indexed(A / "audit/screen_sectors.csv")
        self.assertEqual(set(systems), set(review))
        self.assertEqual(set(systems), set(selection))
        self.assertEqual(set(systems), set(main))
        self.assertEqual(len(review), 20)
        for t, e in review.items():
            self.assertEqual(e["gaia_dr4"], systems[t]["gaia_dr4_id"])
            self.assertEqual({e["sector"],e["sector2"]},
                             {selection[t]["sector"],selection[t]["sector2"]})
        source = indexed(RESULTS / "recheck21.csv")
        self.assertEqual(set(source)-set(review), {"278956474B"})
        self.assertEqual(source["278956474B"]["count_in_family"], "0")
        self.assertEqual(sum(int(r["n_primary"]) for r in systems.values()), 3453)

    def test_timing_and_phase(self):
        timed = indexed(RESULTS / "timing20.csv")
        phase = indexed(RESULTS / "recheck21.csv")
        independent = indexed(A / "audit/continuous_by_tic.csv")
        dense = indexed(A / "controls-20.csv")
        for t, y in timed.items():
            self.assertAlmostEqual(float(y["orbit_fit_s"]), float(dense[t]["orbit_rms_s"]), places=5)
            self.assertAlmostEqual(float(y["orbit_held_s"]), float(independent[t]["gaia_cv"]), places=5)
            self.assertAlmostEqual(float(y["linear_held_s"]), float(independent[t]["linear_cv"]), places=5)
            self.assertEqual(int(y["far_sine_and_improves"]), int(phase[t]["both_pass"]))
            self.assertEqual(int(y["held_improves"]),int(float(y["orbit_held_s"])<float(y["linear_held_s"])))
        counts = {key:sum(int(r[key]) for r in timed.values()) for key in
                  ("far_sine_passes", "far_sine_and_improves", "all_sine_and_improves",
                   "kepler_fit_passes", "kepler_held_passes")}
        self.assertEqual(list(counts.values()), [16, 15, 9, 7, 5])
        self.assertEqual(timed[TIC]["kepler_held_passes"], "0")
        self.assertEqual(timed[TIC]["kepler_fit_passes"], "1")
        avg = sum(float(phase[t]["null_both"]) for t in timed)
        baseline = next(r for r in rows(RESULTS/"calibration.csv") if r["test"]=="both")
        self.assertAlmostEqual(avg, float(baseline["expected"]), places=6)
        self.assertAlmostEqual(avg, 5.681, delta=.01)
        self.assertEqual(int(baseline["actual"]), 15)

    def test_independent_continuous_check(self):
        baseline = rows(A/"audit/continuous_summary.csv")[0]
        self.assertEqual([int(baseline[k]) for k in ("n","far_cv_passes","full_cv_passes")], [20,15,9])
        self.assertAlmostEqual(float(baseline["far_cv_expectation"]),5.688,delta=.01)
        original, omitted = rows(A/"audit/omitted_summary.csv")
        self.assertEqual(int(original["n"]),int(omitted["n"]))
        self.assertEqual([int(r["full_cv_passes"]) for r in (original,omitted)], [7,4])
        self.assertEqual([int(r["far_cv_passes"]) for r in (original,omitted)], [12,10])
        eligible = set(indexed(A/"audit/omitted_by_tic.csv"))
        outside = set(indexed(A/"audit/omitted_exclusions.csv"))
        self.assertEqual(len(eligible), 14)
        self.assertFalse(eligible & outside)
        self.assertEqual(eligible | outside, set(indexed(RESULTS/"timing20.csv")))

    def test_spectra_and_alternate_period(self):
        raw = indexed(A/"availability/audit.csv")
        self.assertEqual(sum(int(r["n_spectra"]) for r in raw.values()),779)
        self.assertEqual(sum(int(r["rvs_single_used"]) for r in raw.values()),549)
        self.assertEqual(sum(int(r["primary_bins"]) for r in raw.values()),347)
        self.assertEqual(sum(int(r["secondary_bins"]) for r in raw.values()),307)
        tracks = indexed(RESULTS/"full20.csv")
        for t, r in tracks.items():
            self.assertEqual(r["n_rv"],raw[t]["n_spectra"])
        target = tracks[TIC]
        for field in ("bad_train_blocks","bad_rv_fits","edge1","edge2"):
            self.assertEqual(target[field],"0")
        self.assertAlmostEqual(float(target["circular_s"]), 47.967, delta=.02)
        self.assertAlmostEqual(float(target["catalogue_s"]), 27.532, delta=.02)
        self.assertEqual([int(target[k]) for k in ("native_either","target_either","n_donor")], [7,22,3601])
        year, sample, alias = rows(RESULTS/"periods.csv")
        self.assertLess(float(alias["rms_s"]), float(sample["rms_s"]))
        self.assertLess(float(sample["rv_rms_kms"]), float(year["rv_rms_kms"]))
        self.assertLess(float(year["rv_rms_kms"]), float(alias["rv_rms_kms"]))

    def test_clock_and_forecast(self):
        frames = rows(RESULTS/"late_frames.csv")
        self.assertEqual([int(r["sector"]) for r in frames], [100,101,102])
        self.assertEqual(sum(int(r["n_compared"]) for r in frames), 31134)
        for r in frames:
            self.assertEqual(max((f"lag{i}" for i in range(-2,3)),key=lambda k:float(r[k])), "lag0")
        for r in rows(RESULTS/"qlp_test.csv"):
            self.assertEqual(int(r["n_matched"]), 62)
            self.assertLess(float(r["circular_s"]), float(r["year_s"]))
        plan = rows(A/"schedule/changes.csv")[0]
        self.assertAlmostEqual(float(plan["free"]),23.51,delta=.01)
        self.assertAlmostEqual(float(plan["year"]),-34.84,delta=.01)

    def test_standalone_atlas_matches_builder(self):
        self.assertEqual((ROOT/"docs/atlas.html").read_text(encoding="utf-8"), catalog.html(catalog.load()))


if __name__ == "__main__":
    unittest.main()
