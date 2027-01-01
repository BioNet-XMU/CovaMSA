"""Run from the repository root with python -m unittest discover -s tests -v."""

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
from table_s12 import member_scores, pooled_z, ranks


class TableS12Tests(unittest.TestCase):
    def test_table_s3_column_names(self):
        # The bundled archive and a current export must give the same selection.
        original = read_table_s3()[0]
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "table_s3.csv"
            header = ("Comparison,Metabolite_set_ID,Members,ORA_p,ORA_q,Global_Test_p,"
                      "Global_Test_q,CovaMSA_distance,CovaMSA_p,CovaMSA_q\n")
            values = "CRC C/H,map00010,8,0.8925,1.0000,0.0230,0.0322,,0.2320,0.6185\n"
            path.write_text(header + values, encoding="utf-8")
            self.assertEqual(read_table_s3(path), [original])
            path.write_text(header.replace("CovaMSA_q", "CovaMSA_p") + values, encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "covariance columns"):
                read_table_s3(path)

    def test_scores_against_closed_forms(self):
        # Orthogonal columns give diagonal covariances. The distance is then
        # the sum of squared differences between regularized standard deviations.
        x = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
        scale = np.array([0.5, 1., 3.])
        shift = np.array([1., -2., 0.5])
        gt = np.vstack((x + shift, x))
        weighted = np.vstack((x * scale, x))
        case = np.arange(8) < 4
        z = pooled_z(gt)
        np.testing.assert_allclose(z.std(axis=0, ddof=1), 1)
        shares, drops = member_scores(z, weighted, case)
        # For a binary label, numerator terms are proportional to
        # squared group mean differences divided by pooled variances.
        terms = shift**2 / gt.var(axis=0, ddof=1)
        distances = (np.sqrt(4/3 * scale**2 + 1e-4) - np.sqrt(4/3 + 1e-4))**2
        np.testing.assert_allclose(shares, terms / terms.sum())
        np.testing.assert_allclose(drops, distances / distances.sum(), atol=1e-12)

    def test_ranks_use_unrounded_values(self):
        np.testing.assert_array_equal(ranks(np.array([0.2001, 0.2002, 0.2001, 0.1])), [2, 1, 2, 4])

    def test_published_comparisons(self):
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder)
            command = [sys.executable, str(ROOT / "run_analysis.py"), "--table-s12",
                       "--output", folder]
            subprocess.run(command, cwd=output, check=True)
            rows = read_csv(output / "Table_S12.csv")
            bcaa = read_csv(output / "Table_S12_BCAA.csv")
            summary = read_csv(output / "Table_S12_summary.csv")

        archive = read_table_s3()
        selected = [(r["Comparison"], r["Pathway_ID"], r["Members"]) for r in archive
                    if float(r["Global_Test_q"]) < 0.10 and float(r["CovaMSA_q"]) < 0.10]
        self.assertEqual([(r["Comparison"], r["Set ID"], r["Members (n)"]) for r in rows], selected)
        self.assertEqual(len(rows), 36)
        discordant = []
        for setting, n, counts in zip(("Primary", "Standardized"), (21, 23), summary, strict=True):
            changed = set()
            for i, r in enumerate(rows):
                gt = r[f"{setting} Global Test leading member"].split()[0]
                cov = r[f"{setting} CovaMSA leading member"].split()[0]
                if gt != cov:
                    changed.add(i)
                self.assertEqual(r[f"{setting} Leading members"], "Same" if gt == cov else "Different")
            self.assertEqual(len(changed), n)
            discordant.append(changed)
            self.assertEqual((counts["Analysis"], int(counts["Comparisons"]), int(counts["Different"])),
                             (setting, 36, n))
            self.assertAlmostEqual(float(counts["Fraction different"]), n / 36)
        self.assertEqual(len(discordant[0] & discordant[1]), 18)
        self.assertEqual(Counter(rows[i]["Comparison"].split()[0] for i in discordant[0]),
                         {"T2DM": 20, "CRC": 1})
        crc = next(r for r in rows if r["Comparison"] == "CRC C/H" and r["Set ID"] == "map00650")
        self.assertEqual(crc["Primary CovaMSA leading member"], "C01089 Malonic acid/3HBA")

        self.assertEqual([r["KEGG ID"] for r in bcaa],
                         ["C00183", "C00233", "C00123", "C00407", "C00164", "C00141", "C02170"])
        for r in bcaa:
            self.assertEqual((r["Comparison"], r["Set ID"]), ("T2DM D/H", "hsa00280"))
        for setting, ranks_cov, weights, valine, methylmalonate in [
            ("Primary", [6, 4, 5, 2, 3, 7, 1], [1/3, 1/3, 1/2, 1/2, 1/4, 1/4, 1/3],
             (0.307342298644421, 0.0108397454497973), (0.019182589499569, 0.916903142425379)),
            ("Standardized", [7, 6, 5, 2, 3, 4, 1], [1.] * 7,
             (0.290415580810766, 0.0578505865359173), (0.032304188979507, 0.703817554951805)),
        ]:
            def column(field):
                return np.array([float(r[f"{setting} {field}"]) for r in bcaa])

            shares = column("Global Test score share")
            drops = column("CovaMSA distance reduction")
            self.assertAlmostEqual(shares.sum(), 1.)
            np.testing.assert_array_equal(column("Global Test rank"), np.arange(1, 8))
            np.testing.assert_array_equal(column("CovaMSA rank"), ranks_cov)
            np.testing.assert_allclose(column("CovaMSA weight"), weights)
            np.testing.assert_allclose([shares[0], drops[0]], valine, rtol=1e-9)
            np.testing.assert_allclose([shares[-1], drops[-1]], methylmalonate, rtol=1e-9)
