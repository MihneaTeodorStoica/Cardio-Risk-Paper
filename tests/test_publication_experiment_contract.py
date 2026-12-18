# SPDX-License-Identifier: MIT
from __future__ import annotations

import json
import subprocess
import sys
import textwrap
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from experiments.public_synthetic import adapters

PREVENT, QRISK3, SMART2 = adapters.TASKS
PREVENT_ROWS = [
    (53, 131, 197, 47, 24, 76, 0, 1, 0, 1, 0),
    (68, 149, 256, 61, 32, 55, 1, 0, 1, 0, 1),
]
QRISK_ROWS = [
    (25, 22, 3.3, 110, 6, -2, 0, 2, 1, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0, 1),
    (84, 34, 6.1, 159, 19, 3, 1, 7, 4, 2, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0),
]
SMART_ROWS = [
    (42, 114, 2.4, 101, 9.5, 0.6, 0, 5, 0, 1, 1, 1, 0, 0, 0),
    (74, 163, 5.2, 48, 16, 5.4, 1, 7, 1, 0, 0, 0, 1, 1, 1),
]


def constant_score(task, rows):
    return np.full(len(rows), {PREVENT: 4.0, QRISK3: 7.0, SMART2: 15.0}[task])


class ContractTests(unittest.TestCase):
    def test_learned_path_can_import_and_score_without_the_reference_package(self):
        code = textwrap.dedent(f"""\
            import json
            import sys
            from importlib.abc import MetaPathFinder

            class NoReference(MetaPathFinder):
                def find_spec(self, fullname, path=None, target=None):
                    if fullname == "cvd_risk" or fullname.startswith("cvd_risk."):
                        raise AssertionError("learned path tried to import the reference")

            sys.meta_path.insert(0, NoReference())
            from experiments.public_synthetic import adapters

            def teacher_trap(*args):
                raise AssertionError("learned path called exact")

            adapters.exact = teacher_trap
            record = adapters.request({PREVENT!r}, {PREVENT_ROWS[0]!r})
            print(json.dumps(adapters.route([record], lambda task, rows: [9.25])))
            """)
        process = subprocess.run(
            [sys.executable, "-c", code], cwd=Path(__file__).resolve().parents[1],
            check=True, capture_output=True, text=True, timeout=10,
        )
        self.assertEqual(json.loads(process.stdout), [{
            "task": PREVENT, "status": "ok", "endpoint": "ascvd", "horizon_years": 10,
            "risk_percent": 9.25,
        }])

    def test_mixed_requests_preserve_order_and_duplicates_without_calling_teacher(self):
        valid = adapters.request(PREVENT, PREVENT_ROWS[0])
        missing = dict(valid)
        del missing["egfr"]
        records = [
            {"task": "unsupported"}, missing, dict(valid, sbp=float("nan")),
            adapters.request(QRISK3, QRISK_ROWS[1]), valid,
            adapters.request(SMART2, SMART_ROWS[0]), valid,
        ]
        batches = []

        def scorer(task, rows):
            batches.append((task, rows))
            # Different synthetic outputs for duplicate positions catch lost or reordered rows.
            return np.arange(len(rows), dtype=float) + constant_score(task, rows)

        with patch.object(adapters, "exact", side_effect=AssertionError("teacher called")):
            routed = adapters.route(records, scorer)
        self.assertEqual(routed, [
            dict(task="unsupported", status="unsupported_task", endpoint=None,
                 horizon_years=None, risk_percent=None),
            dict(task=PREVENT, status="invalid_input", endpoint="ascvd",
                 horizon_years=10, risk_percent=None),
            dict(task=PREVENT, status="invalid_input", endpoint="ascvd",
                 horizon_years=10, risk_percent=None),
            dict(task=QRISK3, status="ok", endpoint="cvd", horizon_years=10, risk_percent=7.0),
            dict(task=PREVENT, status="ok", endpoint="ascvd", horizon_years=10, risk_percent=4.0),
            dict(task=SMART2, status="ok", endpoint="recurrent_ascvd",
                 horizon_years=10, risk_percent=15.0),
            dict(task=PREVENT, status="ok", endpoint="ascvd", horizon_years=10, risk_percent=5.0),
        ])
        self.assertEqual(dict(batches), {
            PREVENT: [PREVENT_ROWS[0], PREVENT_ROWS[0]], QRISK3: [QRISK_ROWS[1]], SMART2: [SMART_ROWS[0]],
        })
        self.assertEqual(len(batches), 3)

    def test_strict_codes_ranges_and_conditioned_features(self):
        qrisk = adapters.request(QRISK3, QRISK_ROWS[0])
        smart = adapters.request(SMART2, SMART_ROWS[0])
        prevent = adapters.request(PREVENT, PREVENT_ROWS[0])
        bad = [
            dict(qrisk, ethnicity="pakistani"), dict(qrisk, smoking=-1), dict(qrisk, diabetes=3),
            dict(qrisk, sex=True), dict(qrisk, sex=0.0), dict(qrisk, af="0"),
            dict(qrisk, af=2), dict(qrisk, af=0.5), dict(qrisk, af=False),
            dict(qrisk, erectile_dysfunction=1), dict(qrisk, age=24), dict(qrisk, age=85),
            dict(qrisk, age=25.5), dict(prevent, bmi=40), dict(prevent, hdl_chol=20),
            dict(prevent, sbp=float("inf")), dict(prevent, age="53"),
            dict(smart, cad=0, cerebrovascular=0, pad=0, aaa=0),
            dict(smart, age=40, years_since_diagnosis=10.01),
        ]
        with patch.object(adapters, "exact", side_effect=AssertionError("teacher called")):
            routed = adapters.route(bad + [qrisk, dict(qrisk, age=84), smart], constant_score)
        self.assertTrue(all(result["status"] == "invalid_input" for result in routed[:-3]))
        self.assertTrue(all(result["risk_percent"] is None for result in routed[:-3]))
        self.assertEqual([result["status"] for result in routed[-3:]], ["ok"] * 3)

    def test_bad_output_shape_or_range_fails_instead_of_becoming_rejection(self):
        record = adapters.request(PREVENT, PREVENT_ROWS[0])
        for scores, message in [([[3.0]], "shape"), ([float("nan")], "finite"), ([100.01], "finite")]:
            with self.subTest(scores=scores), self.assertRaisesRegex(ValueError, message):
                adapters.route([record], lambda task, rows: scores)
        for fractions, message in [([[0.3]], "shape"), ([1.001], "finite")]:
            with self.subTest(fractions=fractions), self.assertRaisesRegex(ValueError, message):
                with patch.object(adapters, "_reference", return_value=lambda **kwargs: fractions):
                    adapters.exact(PREVENT, [PREVENT_ROWS[0]])

    def test_synthetic_streams_are_distinct_and_exclusions_do_not_refill(self):
        counts = adapters.CONFIG["sampling"]["smoke"]
        seeds = adapters.CONFIG["sampling"]
        for task in adapters.TASKS:
            with self.subTest(task=task):
                train = adapters.generate(task, seeds["train_seed"], counts["train"])
                test = adapters.generate(task, seeds["test_seed"], counts["test"], exclude=train)
                self.assertEqual(len(set(train)), counts["train"])
                self.assertEqual(len(test), counts["test"])
                self.assertEqual(len(set(test)), counts["test"])
                self.assertTrue(set(train).isdisjoint(test))
                self.assertEqual(
                    adapters.generate(task, seeds["test_seed"], counts["test"], exclude=[*train, test[0]]),
                    test[1:],
                )
                routed = adapters.route([adapters.request(task, row) for row in test], constant_score)
                self.assertEqual([result["status"] for result in routed], ["ok"] * counts["test"])

    def test_exact_dispatch_matches_direct_vectorized_upstream_calls(self):
        from cvd_risk.prevent import prevent
        from cvd_risk.qrisk3 import DIABETES, ETHNICITY, SMOKING, qrisk3
        from cvd_risk.smart2 import smart2
        from cvd_risk.smart2.smart2 import REGION_NAMES

        self.assertEqual(adapters.CATEGORIES[QRISK3], {
            "sex": ("female", "male"), "ethnicity": ETHNICITY, "smoking": SMOKING, "diabetes": DIABETES,
        })
        self.assertEqual(adapters.CATEGORIES[SMART2]["region"], REGION_NAMES)
        expected = {
            PREVENT: prevent(
                age=[53, 68], sex=["female", "male"], sbp=[131, 149], bp_treated=[1, 0],
                total_chol=np.array([197, 256]) * 0.02586, hdl_chol=np.array([47, 61]) * 0.02586,
                statin=[0, 1], diabetes=[1, 0], smoker=[0, 1], egfr=[76, 55], bmi=[24, 32],
                model="base", years=10, outcome="ascvd",
            ),
            QRISK3: qrisk3(
                age=[25, 84], sex=["female", "male"], ethnicity=["pakistani", "chinese"],
                smoking=["ex", "heavy"], bmi=[22, 34], chol_hdl_ratio=[3.3, 6.1], sbp=[110, 159],
                sbp_sd=[6, 19], townsend=[-2, 3], diabetes=["none", "type2"], af=[0, 1],
                atypical_antipsychotics=[1, 0], corticosteroids=[0, 1], erectile_dysfunction=[0, 1],
                migraine=[1, 0], rheumatoid_arthritis=[0, 1], ckd=[0, 1], severe_mental_illness=[1, 0],
                sle=[0, 1], bp_treated=[0, 1], family_history=[1, 0],
            ),
            SMART2: smart2(
                age=[42, 74], sex=["female", "male"], smoker=[0, 1], diabetes=[1, 0], sbp=[114, 163],
                non_hdl_chol=[2.4, 5.2], egfr=[101, 48], hscrp=[0.6, 5.4], years_since_diagnosis=[9.5, 16],
                cad=[1, 0], cerebrovascular=[0, 1], pad=[0, 1], aaa=[0, 1], region=["australia", "north_america"],
                antithrombotic=[1, 0], horizon=10,
            ),
        }
        records = []
        risk_percent = []
        for index in range(2):
            for task, rows in zip(adapters.TASKS, (PREVENT_ROWS, QRISK_ROWS, SMART_ROWS), strict=True):
                records.append(adapters.request(task, rows[index]))
                risk_percent.append(expected[task][index] * 100.0)
        results = adapters.route(records, adapters.exact)
        self.assertEqual([result["status"] for result in results], ["ok"] * 6)
        np.testing.assert_allclose([result["risk_percent"] for result in results], risk_percent, rtol=0, atol=1e-12)
