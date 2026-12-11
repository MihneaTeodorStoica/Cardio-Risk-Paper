# SPDX-License-Identifier: MIT
"""Check statistical edge cases and dependency-free aggregate reconciliation."""

import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from experiments.public_synthetic import report


class SyntheticStatisticsTest(unittest.TestCase):
    def test_fidelity_uses_signed_pp_and_inclusive_float_rates(self):
        row = report.metrics("QRISK3", "shared", 0, [0, 10, 20, 30, 40], [0, 11, 15, 40, 39.5])
        self.assertEqual(row["n"], 5)
        self.assertAlmostEqual(row["mean_signed_error_pp"], 1.1)
        self.assertAlmostEqual(row["mae_pp"], 3.3)
        self.assertAlmostEqual(row["p95_pp"], 9.0)
        self.assertAlmostEqual(row["p99_pp"], 9.8)
        self.assertEqual(row["max_pp"], 10.0)
        self.assertEqual([row[f"count_ge_{cut}pp"] for cut in (1, 5, 10)], [3, 2, 1])
        self.assertEqual([row[f"rate_ge_{cut}pp"] for cut in (1, 5, 10)], [0.6, 0.4, 0.2])
        self.assertAlmostEqual(row["ge_5pp_ci95_low"], 0.1176207742326478)
        self.assertAlmostEqual(row["ge_5pp_ci95_high"], 0.769275718723987)

    def test_fidelity_refuses_nonfinite_scores_and_unaligned_shapes(self):
        for estimated in ([0, float("nan")], [[2], [3]], [2]):
            with self.subTest(estimated=estimated), self.assertRaises(ValueError):
                report.metrics("SMART2", "shared", 0, [2, 3], estimated)

    def test_boundary_equality_and_multi_band_changes(self):
        truth = [2.999, 3.0, 5.0, 10.0]
        self.assertEqual(report.bands(truth).tolist(), [0, 1, 2, 3])
        result = report.crossing("shared", 0, "broad", "", truth, [5.0, 2.99, 10.0, 10.0])
        self.assertEqual((result["n"], result["up"], result["down"], result["disagree"]), (4, 2, 1, 3))
        self.assertEqual(result["rate"], 0.75)
        self.assertAlmostEqual(result["ci95_low"], 0.3006418425824018)
        self.assertAlmostEqual(result["ci95_high"], 0.9544127391902995)
        self.assertEqual((result["below"], result["at_or_above"]), ("", ""))

    def test_near_cut_counts_only_crossings_of_its_named_cut(self):
        result = report.crossing("independent", 0, "near", 3, [2.99, 3, 3.1, 2.95], [3, 2.99, 12, 0])
        self.assertEqual((result["below"], result["at_or_above"]), (2, 2))
        self.assertEqual((result["up"], result["down"], result["rate"]), (1, 1, 0.5))
        self.assertEqual((result["ci95_low"], result["ci95_high"]), ("", ""))

    def test_unfilled_cut_is_not_reported_as_zero_percent(self):
        result = report.crossing("shared", 0, "near", 5, [], [])
        self.assertEqual((result["n"], result["disagree"], result["rate"]), (0, 0, ""))

    def test_primary_uses_equal_task_weights_even_with_unequal_row_counts(self):
        result = report.primary({"SMART2": [-2], "PREVENT-ASCVD": [0, 4], "QRISK3": [3] * 8})
        self.assertAlmostEqual(result["estimate_pp"], 1)
        self.assertAlmostEqual(result["ci95_low_pp"], 1 / 3)
        self.assertAlmostEqual(result["ci95_high_pp"], 5 / 3)


class AggregateVerificationTest(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.tables = self.root / "paper/tables"
        self.tables.mkdir(parents=True)

    def _cohort(self, primary_disagree):
        (self.tables / "cohort-ledger.csv").write_text(
            "scope,n,groups,disagree,up,down,rate,ci95_low,ci95_high\n"
            f"primary,2920,2916,{primary_disagree},{primary_disagree},0,{primary_disagree / 2920},"
            "0.006500171057133082,0.013720447778412932\n"
            f"restricted,1039,1039,7,7,0,{7 / 1039},0.0019249278152069298,0.011549566891241578\n"
            "synthetic,10000,10000,110,66,44,0.011,,\n",
            encoding="utf-8",
        )

    def test_count_tamper_fails_even_when_the_denominator_and_rate_reconcile(self):
        self._cohort(29)
        report.verify(self.root)
        self._cohort(30)
        with self.assertRaisesRegex(ValueError, "Frozen PREVENT band count differs: primary"):
            report.verify(self.root)

    def test_verify_cli_runs_without_installed_site_packages(self):
        self._cohort(29)
        result = subprocess.run(
            [sys.executable, "-S", "-m", "experiments.public_synthetic.report", "verify", "--root", str(self.root)],
            cwd=Path(__file__).resolve().parents[1], check=True, capture_output=True, text=True,
        )
        self.assertIn("Aggregate verification passed", result.stdout)

    def test_changed_figure_and_missing_fragment_fail(self):
        namespace = self.tables / "clinical-v2"
        namespace.mkdir()
        fragment = namespace / "headline.md"
        figure = namespace / "tails.svg"
        fragment.write_bytes(b"An aggregate result.\n")
        figure.write_bytes(b'<svg xmlns="http://www.w3.org/2000/svg"/>\n')
        (namespace / "table_manifest.json").write_text(json.dumps({
            "fragments": {fragment.name: hashlib.sha256(fragment.read_bytes()).hexdigest()},
            "figures": {figure.name: hashlib.sha256(figure.read_bytes()).hexdigest()},
        }), encoding="utf-8")
        report.verify(self.root)
        figure.write_bytes(b'<svg xmlns="http://www.w3.org/2000/svg"><g/></svg>\n')
        with self.assertRaisesRegex(ValueError, "SHA-256 mismatch: tails.svg"):
            report.verify(self.root)
        fragment.unlink()
        with self.assertRaisesRegex(ValueError, "Missing or unsafe receipt file: headline.md"):
            report.verify(self.root)


if __name__ == "__main__":
    unittest.main()
