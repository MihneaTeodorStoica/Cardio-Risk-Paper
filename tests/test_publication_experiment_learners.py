# SPDX-License-Identifier: MIT
"""Exercise the learner format and scoring with invented weights, without fitting."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from experiments.public_synthetic import learners
from experiments.public_synthetic.adapters import CONTINUOUS, FIELDS, TASKS, request, route


_PREVENT = "PREVENT-ASCVD"
_SMART = "SMART2"


def _prevent(age, sex):
    return (age, 120.0, 170.0, 55.0, 23.0, 80.0, sex, 0, 0, 0, 0)


def _numeric_artifact(shared):
    arrays = {
        key: np.zeros(shape, dtype="<f8")
        for key, shape in learners._array_shapes(shared).items()
    }
    for key in arrays:
        if key.endswith("_divisor"):
            arrays[key].fill(1)
    arrays["task0_mean"][0] = 50
    arrays["task0_divisor"][0] = 10
    return arrays


def _attach_prevent_network(arrays, shared):
    prefix = "shared" if shared else "task0"
    offset = len(TASKS) if shared else 0
    sex = offset + len(CONTINUOUS[_PREVENT])
    w0 = arrays[f"{prefix}_w0"]
    w0[offset, 0] = 0.2
    w0[sex, 0] = -0.2
    w0[sex + 1, 0] = 0.4
    if shared:
        w0[0, 0] = 0.1
        # Any activation in a different task indicator or feature block is wrong.
        w0[1:offset, 0] = 20
        w0[offset + len(FIELDS[_PREVENT]) + 1:, 0] = 20
    arrays[f"{prefix}_b0"][1] = -0.5
    arrays[f"{prefix}_w1"][0, 0] = 1
    arrays[f"{prefix}_w1"][1, 0] = -1
    arrays[f"{prefix}_b1"][:2] = [-0.1, -0.5]
    arrays[f"{prefix}_w2"][:2, 0] = [2, -1]
    arrays[f"{prefix}_b2"][0] = -0.1


def _unpickle_probe():
    raise AssertionError("an artifact must not deserialize Python objects")


class _PickleProbe:
    def __reduce__(self):
        return _unpickle_probe, ()


class LearnersTest(unittest.TestCase):
    def test_numeric_exports_score_with_active_block_and_two_relu_layers(self):
        rows = [_prevent(50, 0), _prevent(50, 1), _prevent(70, 1)]
        with TemporaryDirectory() as work:
            for shared, expected in ((True, [0, 70, 100]), (False, [0, 50, 100])):
                with self.subTest(shared=shared):
                    # Route is identified by the arrays, not by the filename.
                    artifact = Path(work) / "renamed.npz"
                    arrays = _numeric_artifact(shared)
                    _attach_prevent_network(arrays, shared)
                    if not shared:
                        arrays["task2_b2"][0] = 0.23
                    np.savez(artifact, **arrays)
                    with patch("experiments.public_synthetic.adapters._reference",
                               side_effect=AssertionError("learned route called exact scoring")):
                        score = learners.load(artifact)
                        routed = route([request(_PREVENT, row) for row in rows], score)
                    self.assertTrue(all(result["status"] == "ok" for result in routed))
                    np.testing.assert_allclose([result["risk_percent"] for result in routed], expected,
                                               atol=1e-12, rtol=0)
                    if not shared:
                        smart_row = (60, 120.0, 4.0, 80.0, 2.0, 1.0, 1, 0, 0, 0, 0, 1, 0, 0, 0)
                        np.testing.assert_allclose(score(_SMART, [smart_row]), [23], atol=1e-12, rtol=0)

    def test_rejects_pickled_or_malformed_numeric_arrays(self):
        with TemporaryDirectory() as work:
            artifact = Path(work) / "malformed.npz"
            biases = (np.array([_PickleProbe()], dtype=object), np.zeros(2), np.array([np.nan]))
            for bias in biases:
                with self.subTest(dtype=bias.dtype, shape=bias.shape):
                    arrays = _numeric_artifact(True)
                    arrays["shared_b2"] = bias
                    np.savez(artifact, **arrays)
                    with self.assertRaises(ValueError):
                        learners.load(artifact)

    def test_population_divisor_is_one_for_a_constant_float_column(self):
        n = 12
        design = np.full((n, len(CONTINUOUS[_PREVENT])), 18.6)
        design[:, 0] = np.arange(n)
        mean, divisor = learners._standardizer(_PREVENT, design)
        np.testing.assert_allclose(divisor[0], np.sqrt((n**2 - 1) / 12), atol=1e-12, rtol=0)
        np.testing.assert_equal(divisor[1:], 1.0)
        learners._scale(_PREVENT, design, mean, divisor)
        np.testing.assert_equal(design[:, 1:], 0.0)

    def test_numeric_identity_includes_shape_and_values_not_array_layout(self):
        weights = np.arange(6.0).reshape(2, 3)
        digest = learners._array_digest({"weights": weights, "bias": np.ones(3)})
        column_major = {"bias": np.ones(3), "weights": np.asfortranarray(weights)}
        reshaped = {"weights": weights.reshape(3, 2), "bias": np.ones(3)}
        self.assertEqual(digest, learners._array_digest(column_major))
        self.assertNotEqual(digest, learners._array_digest(reshaped))
        self.assertNotEqual(digest, learners._array_digest({"weights": weights, "bias": np.zeros(3)}))
