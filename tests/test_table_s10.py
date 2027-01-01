"""Run from the repository root with python -m unittest discover -s tests."""

from collections import Counter
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from run_analysis import read_csv, read_table_s3
from covamsa_reference import group_distance
from table_s10 import paired_p_values, status


class TableS10Tests(unittest.TestCase):
    def test_batches_match_direct_permutations(self):
        # Independently score each draw using np.cov and the reference square roots.
        logs = np.random.default_rng(27).normal(size=(30, 4)) * [0.1, 2, 1, 4]
        degrees = np.array([2, 5, 1, 3])
        sd = logs.std(axis=0, ddof=1)
        scales = (logs / degrees, (logs - logs.mean(axis=0)) / sd / degrees)
        n_case = 10

        def score(case):
            return np.array([group_distance(x, case, 1e-4 * np.eye(4)) for x in scales])

        observed = score(np.arange(len(logs)) < n_case)
        rng = np.random.default_rng(16)
        checkpoints = (19, 113)
        draws = []
        for _ in range(checkpoints[-1]):
            case = np.zeros(len(logs), dtype=bool)
            case[rng.permutation(len(logs))[:n_case]] = True
            draws.append(score(case) >= observed)
        expected = [(1 + np.sum(draws[:b], axis=0)) / (b + 1) for b in checkpoints]
        for batch_size in (8, 128):
            actual = paired_p_values(logs, n_case, degrees, sd, observed, 16, checkpoints,
                                     batch_size=batch_size)
            np.testing.assert_array_equal(actual, expected)

    def test_threshold_uses_unrounded_values(self):
        self.assertEqual(status(0.1, 0.099999), "Pooled z scale only")

    def test_published_comparison(self):
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder)
            command = [sys.executable, str(ROOT / "run_analysis.py"), "--table-s10",
                       "--output", folder]
            subprocess.run(command, cwd=output, check=True)
            subprocess.run([*command, "--permutations", "999"], cwd=output, check=True)
            full = read_csv(output / "Table_S10.csv")
            primary = read_csv(output / "Table_S10_999.csv")

        archived = {r["Pathway_ID"]: r for r in read_table_s3()
                    if r["Comparison"] == "T2DM D/H"}
        self.assertEqual(len(full), 40)
        self.assertEqual([r["Set ID"] for r in full], sorted(archived))
        for row, short in zip(full, primary, strict=True):
            self.assertEqual({k: row[k] for k in short}, short)
            ref = archived[row["Set ID"]]
            self.assertEqual((row["Log p"], row["Log q"]), (ref["CovaMSA_p"], ref["CovaMSA_q"]))

        before = "q < 0.10 status"
        after = "q < 0.10 status (99,999 permutations)"
        for field, z_only, neither in [(before, 4, 5), (after, 3, 6)]:
            self.assertEqual(Counter(r[field] for r in full), {
                "Significant on both scales": 25, "Log scale only": 6,
                "Pooled z scale only": z_only, "Not significant on either scale": neither,
            })
        changed = [r for r in full if r[before] != r[after]]
        self.assertEqual([r["Set ID"] for r in changed], ["hsa00340"])
        histidine = changed[0]
        self.assertEqual(histidine["Pooled-z q"], "0.0814")
        self.assertEqual(histidine["Log p (99,999 permutations)"], "0.14610")
        self.assertEqual(histidine["Pooled-z p (99,999 permutations)"], "0.07481")
        self.assertAlmostEqual(float(histidine["Pooled-z q (99,999 permutations)"]), 0.10318620689655172)
