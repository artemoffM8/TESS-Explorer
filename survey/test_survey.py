"""Offline regression and decision-boundary tests for the publication subset."""
import json
import unittest

import numpy as np

from . import search
from .__main__ import EXAMPLE, differences, run


class ReplayTests(unittest.TestCase):
    def test_selected_targets(self):
        manifest = json.loads((EXAMPLE / "manifest.json").read_text())
        expected = json.loads((EXAMPLE / "expected.json").read_text())
        self.assertEqual({str(case["tic"]) for case in manifest}, set(expected))
        for case in manifest:
            tic = str(case["tic"])
            with self.subTest(tic=tic):
                actual = run(case, EXAMPLE)
                self.assertEqual(differences(expected[tic], actual), [])

    def test_distinct_period_or_phase_must_stop_pixel_gate(self):
        t = np.array([10., 12.])
        initial = dict(period=2., epoch_btjd=1.)
        repeated = dict(period=2., epoch_btjd=1., passed=1, score=10.)
        self.assertEqual(search.compare(initial, (t, repeated))["pixel_queue"], 1)
        for override in [dict(period=1.), dict(epoch_btjd=1.1), dict(passed=0)]:
            check = search.compare(initial, (t, {**repeated, **override}))
            self.assertEqual(check["pixel_queue"], 0)

    def test_epoch_difference_is_absolute(self):
        changed = differences({"epoch_btjd": 1600.}, {"epoch_btjd": 1600. + 1 / 86400})
        self.assertEqual(len(changed), 1)

    def test_at_least_three_samples_per_event(self):
        t = np.array([-.02, .02, 1.98, 2., 2.02])
        self.assertEqual(len(search.events(t, -np.ones(5), 2., 0., .1)), 1)

    def test_reject_invalid_bls_input(self):
        with self.assertRaises(ValueError):
            search.boxes(np.arange(50.), np.ones(50))
        with self.assertRaises(ValueError):
            search.boxes(np.zeros(50), np.arange(50.))


if __name__ == "__main__":
    unittest.main()
