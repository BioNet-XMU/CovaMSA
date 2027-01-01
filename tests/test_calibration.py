"""Fast checks for Figure S2 and Tables S14–S15. No external inputs required."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from covamsa_reference import covamsa, group_distance
import permutation_simulations as sim
import table_s14_s15 as summary


class CalibrationTests(unittest.TestCase):
    def test_designs(self):
        full = sim.designs("calibration")
        self.assertEqual(sum(job.n for job in full), 165000)
        self.assertEqual(len(full), len({(job.seed, job.index) for job in full}))
        self.assertEqual(set(full), set(sim.designs("table_s14")) | set(sim.designs("table_s15")))
        self.assertEqual(sim.designs("figure_s2"), sim.SWEEPS)
        self.assertEqual([j.index for j in sim.REPEATS], [16, 21])

    def test_shifted_statistics_against_reference(self):
        x, mask = sim.sample(sim.SWEEPS[1], 13)
        labels = mask[:12]
        actual = sim.scores(x, labels, sweep=True)
        for j, shift in enumerate(sim.SHIFTS):
            y = x.copy()
            y[labels[0]] += shift
            expected = [group_distance(y, case, 1e-4 * np.eye(6)) for case in labels]
            np.testing.assert_allclose(actual[j], expected, rtol=0, atol=1e-10)
        np.testing.assert_allclose(actual[:, 0], actual[0, 0], rtol=0, atol=1e-10)
        self.assertGreater(np.ptp(actual[:, 1]), 1e-3)

    def test_full_permutation_p_against_reference(self):
        # Independent implementation: actually translate, center and permute the rows.
        job = sim.VALIDATIONS[23]
        x, mask = sim.sample(job, 0)
        counts = sim.replicate(job, 0)
        case = mask[0]
        for shift, center, j in [(0, False, 0), (.8, False, 1), (0, True, 2), (.8, True, 2)]:
            y = x.copy()
            y[case] += shift
            if center:
                for group in (case, ~case):
                    y[group] -= y[group].mean(0)
            seed = np.random.SeedSequence([job.seed, job.index, 0, 1])
            row = covamsa(y, (~case).astype(int), {"set": range(6)}, seed=seed,
                          permutations=1999)[0]
            self.assertEqual(row[2], (1 + int(counts[j])) / 2000)

    def test_replicates_and_cache(self):
        sweep = sim.replicate(sim.SWEEPS[0], 0)
        np.testing.assert_array_equal(sweep[:, 0], [1369, 1380, 1454, 1531, 1573, 1632, 1674])
        for job, expected in ((sim.CHECKS[1], [925, 1057, 911]),
                              (sim.VALIDATIONS[15], [452, 540, 403]),
                              (sim.VALIDATIONS[16], [852, 753, 802]),
                              (sim.REPEATS[1], [789, 884, 767])):
            with self.subTest(job=job), tempfile.TemporaryDirectory() as tmp:
                task = (job, 0, 1, Path(tmp))
                np.testing.assert_array_equal(sim._block(task)[2][0], expected)
                with patch.object(sim, "replicate", side_effect=AssertionError("Cache miss")):
                    np.testing.assert_array_equal(sim._block(task)[2][0], expected)

    def test_strict_rejection_wilson_and_ties(self):
        np.testing.assert_array_equal(summary.rejected(np.array([98, 99, 100])), [True, False, False])
        np.testing.assert_allclose(summary._rate(257, 5000),
                                   [257, .0514, .045616565428, .057872216757], atol=1e-12, rtol=0)
        null = np.full((40, 3), 15)
        null[0, 0] = 1
        null[1:5, 0] = 2
        k, w = summary.boundary(null)
        np.testing.assert_array_equal(k, [2, 15, 15])
        np.testing.assert_allclose(w, [.25, .05, .05])
        np.testing.assert_allclose(summary.matched_rates(null, k, w), .05)

    def test_matched_power_resamples_methods_together(self):
        # Identical columns must give the same power in every resample.
        null = np.repeat(np.arange(100)[:, None], 3, axis=1)
        alt = np.repeat(np.arange(12)[:, None], 3, axis=1)
        with patch.object(summary, "N_BOOT", 32):
            limits = summary._bootstrap_boundaries(null, 0)
            out = summary._bootstrap_power(alt, 1, *limits)
        self.assertGreater(np.ptp(out[:, 0]), 0)
        np.testing.assert_array_equal(out[:, 0], out[:, 1])
        np.testing.assert_array_equal(out[:, 0], out[:, 2])

    def test_all_panels_and_pooled_counts(self):
        # Reduced fixture with different batch sizes and counts for each procedure.
        data = {}
        for job in sim.designs("calibration"):
            if job in sim.SWEEPS:
                data[job] = np.tile([250, .3, .32, .5], (2, 7, 1))
            else:
                n = 40 if job in sim.CHECKS else 20
                data[job] = np.full((n, 3), 150)
                data[job][0] = [98, 99, 98]
                data[job][-1] = [99, 99, 98]
        with patch.object(summary, "N_BOOT", 10):
            panels = summary.tables(data, "calibration")
        self.assertEqual({key: len(rows) for key, rows in panels.items()},
                         {"S14A": 14, "S14B": 16, "S15A": 16, "S15B": 32, "S15C": 22})
        self.assertEqual([r[3] for r in panels["S14B"] if r[7] == "Table S2"], [97, 55, 90, 55])
        for name, n in (("S15A", 60), ("S15C", 40)):
            rows = [r for r in panels[name] if r[2] == "Combined"]
            self.assertEqual(len(rows), 4)
            for row in rows:
                self.assertEqual(row[4], n)
                self.assertEqual(row[5], 2 if row[3] == 0 else 0)
                self.assertEqual(row[9], 4)
                self.assertAlmostEqual(row[13], 100 * (row[9] - row[5]) / n)

    def test_options_keep_fixed_design(self):
        for args in (["--table-s14", "--seed", "5"], ["--figure-s2", "--workers", "0"],
                     ["--table-s15", "--permutations", "999"], ["--calibration", "--table-s10"]):
            result = subprocess.run([sys.executable, str(ROOT / "run_analysis.py"), *args],
                                    capture_output=True, text=True)
            self.assertEqual(result.returncode, 2, result.stderr)


if __name__ == "__main__":
    unittest.main()
