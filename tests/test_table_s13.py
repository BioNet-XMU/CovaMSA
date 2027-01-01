"""Check the CRC repeated-ID analysis, including a full three-panel CLI run."""

from importlib.util import find_spec
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from run_analysis import read_csv, read_table_s3
from covamsa_reference import bh_adjust, covamsa, set_indices_and_degrees
from table_s12 import pooled_z


@unittest.skipUnless(find_spec("scipy"), "Install SciPy to run the Table S13 tests")
class TableS13Tests(unittest.TestCase):
    def test_record_order(self):
        from table_s13 import unique_id_mask

        source = ROOT / "data/CRC.csv"
        labels = np.array([r["Group"] for r in read_csv(source)])
        mask = unique_id_mask(source, labels)
        self.assertEqual(mask.sum(), 214)
        with tempfile.TemporaryDirectory() as folder:
            copy = Path(folder) / "CRC.csv"
            lines = source.read_bytes().splitlines()
            copy.write_bytes(b"\r\n".join(lines) + b"\r\n")
            np.testing.assert_array_equal(unique_id_mask(copy, labels), mask)
            # Swapping two records of the same group preserves all group counts.
            lines[35], lines[36] = lines[36], lines[35]
            copy.write_bytes(b"\n".join(lines) + b"\n")
            with self.assertRaisesRegex(ValueError, "original order"):
                unique_id_mask(copy, labels)

    def test_shared_permutations(self):
        from table_s13 import permutation_tests

        logs = np.random.default_rng(52).normal(size=(29, 6))
        labels = np.array(["H"] * 16 + ["P"] * 13)
        case = labels == "P"
        pathways = {"a": [0, 2, 3], "b": [1, 2, 3, 4], "c": [0, 2, 5]}
        sets, degrees = set_indices_and_degrees(pathways, logs.shape[1])
        z = pooled_z(logs)

        # With fixed group sizes the GT numerator is proportional to the sum
        # of squared differences in group means on the pooled z scale.
        def score(y):
            diff = z[y].mean(axis=0) - z[~y].mean(axis=0)
            return np.array([np.sum(diff[ids] ** 2) for ids in sets])

        observed = score(case)
        checkpoints = (19, 83)
        rng = np.random.default_rng(20261119)
        hits = [score(rng.permutation(case)) >= observed for _ in range(checkpoints[-1])]
        for batch in (7, 128):
            distances, results = permutation_tests(logs, z, case, sets, degrees, checkpoints,
                                                   batch_size=batch)
            for stop in checkpoints:
                ref = covamsa(logs, labels, pathways, permutations=stop)
                gt_p = (1 + np.sum(hits[:stop], axis=0)) / (1 + stop)
                p, q = results[stop]
                np.testing.assert_allclose(distances, [r[1] for r in ref], atol=1e-12)
                np.testing.assert_array_equal(p, [gt_p, [r[2] for r in ref]])
                np.testing.assert_allclose(q, [bh_adjust(gt_p), [r[3] for r in ref]])

    def test_published_panels(self):
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder)
            subprocess.run([sys.executable, str(ROOT / "run_analysis.py"), "--table-s13",
                            "--output", folder], cwd=output, check=True)
            a, b, c = [read_csv(output / f"Table_S13_{part}.csv") for part in "ABC"]

        self.assertEqual((len(a), len(b), len(c)), (4, 8, 252))
        archive = [r for r in read_table_s3()
                   if r["Comparison"].startswith("CRC ")]
        samples = ("Full", "Unique ID")
        self.assertEqual([(r["Contrast"], r["Set ID"], r["Sample"], r["Members (n)"]) for r in c],
                         [(r["Comparison"], r["Pathway_ID"], s, r["Members"])
                          for r in archive for s in samples])
        selected = [(r["Comparison"], r["Pathway_ID"]) for r in archive if float(r["CovaMSA_q"]) < .1]
        self.assertEqual([(r["Contrast"], r["Set ID"]) for r in a], selected)
        self.assertEqual([(r["Contrast"], r["Set ID"], r["Sample"]) for r in b],
                         [(*key, s) for key in selected for s in samples])
        self.assertEqual([r["After exclusion"] for r in a],
                         ["Remained significant"] * 3 + ["Lost significance"])
        np.testing.assert_allclose([[float(r[f"{s} CovaMSA q (99999)"]) for s in samples] for r in a],
                                   [[.01134, .08736], [.00042, .03738], [.00126, .00126],
                                    [.01911, .13083]])
        self.assertEqual([r["Standardized CovaMSA leading member"].split()[0] for r in b],
                         ["C00074", "C00074", "C00164", "C00334", "C00074", "C00074", "C01879", "C01879"])
        for r in b[2:4]:
            for field in ("Global Test leading member", "Primary CovaMSA leading member"):
                self.assertEqual(r[field], "C01089 Malonic acid/3HBA")
        np.testing.assert_allclose([float(r["Score share"]) for r in b[2:4]],
                                   [.2072051726750683, .20035502266983474])
        np.testing.assert_allclose([float(r["Standardized distance reduction"]) for r in b[2:4]],
                                   [.2958232865579079, .23234042232198884])

        details = {(r["Contrast"], r["Set ID"], r["Sample"]): r for r in c}
        for row in a:
            self.assertEqual(float(row["Table S3 CovaMSA q (999)"]), .042)
            for sample in samples:
                detail = details[row["Contrast"], row["Set ID"], sample]
                for field in ("CovaMSA q (99999)", "Global Test q (99999)", "ORA q",
                              "CovaMSA q (999)", "CovaMSA q (9999)"):
                    self.assertEqual(row[f"{sample} {field}"], detail[field])

        for comparison, sample, sizes, gt_counts, cov_count in [
            ("CRC C/H", "Full", "66 / 92", [33, 33, 33], 2),
            ("CRC C/H", "Unique ID", "62 / 76", [31, 31, 31], 2),
            ("CRC P/H", "Full", "76 / 92", [0, 0, 0], 0),
            ("CRC P/H", "Unique ID", "76 / 76", [0, 0, 0], 0),
            ("CRC C/P", "Full", "66 / 76", [34, 34, 33], 2),
            ("CRC C/P", "Unique ID", "62 / 76", [33, 33, 33], 1),
        ]:
            rows = [r for r in c if r["Contrast"] == comparison and r["Sample"] == sample]
            self.assertEqual(len(rows), 42)
            self.assertEqual({r["Group sizes (n / n)"] for r in rows}, {sizes})

            def column(field):
                return np.array([float(r[field]) for r in rows])

            for method in ("ORA", "Global Test", "CovaMSA"):
                suffix = "" if method == "ORA" else " (99999)"
                np.testing.assert_allclose(column(f"{method} q{suffix}"),
                                           bh_adjust(column(f"{method} p{suffix}")))
            self.assertFalse((column("ORA q") < .1).any())
            for count, n in zip((999, 9999, 99999), gt_counts, strict=True):
                gt = column(f"Global Test q ({count})") < .1
                cov = column(f"CovaMSA q ({count})") < .1
                self.assertEqual((gt.sum(), cov.sum()), (n, cov_count))
                self.assertTrue(gt[cov].all())
