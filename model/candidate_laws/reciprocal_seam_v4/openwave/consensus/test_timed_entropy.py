"""The stop rule is tested separately from the time-tagged reports."""

from fractions import Fraction as F
from math import cos, acos, log
from pathlib import Path
import json

import numpy as np

from ...runner import check
from . import timed_entropy as m


def test_receipts_and_direct_entropy():
    r = m.read()
    check(r, json.loads(Path(m.__file__).with_suffix(".json").read_bytes()))
    for name, record in r["trials"].items():
        p = np.array(record["probabilities"])
        for k, s in record["summaries"].items():
            weights = np.array(r[k])
            for j in range(2):
                full = []
                for prob, w in zip(p[: len(weights), j], weights, strict=True):
                    full.extend([w * (1 - prob) / 6] * 6 + [w * prob / 3] * 3)
                assert abs(sum(full) - 1) < 1e-13
                conditional = -sum(v * log(v) for v in full) + weights @ np.log(weights)
                assert abs(s["tagged"][j] - conditional) < 1e-13
            if name.startswith("stationary"):
                assert max(abs(x) for x in s["clock_information"]) < 1e-13
            else:
                np.testing.assert_allclose(s["odd"], 4 / 13, rtol=0, atol=2e-14)
                assert min(s["clock_information"]) > 0.024
    t = r["trials"]["oscillating_plus"]["summaries"]
    assert 0.00227 < t["linear"]["fixed_pair_difference"] < 0.00228
    assert -0.00024 < t["quadratic"]["fixed_pair_difference"] < -0.00023


def test_polynomial_and_minimum():
    # The roots have cosines 1/8 and -31/32.
    p = [4, -1, 4]
    q = [16, 31, 16]
    assert np.convolve(p, [1, 1]).tolist() == [4, 3, 3, 4]
    assert np.convolve(p, q).tolist() == [64, 108, 97, 108, 64]
    for j in (-1, 0):
        vals = []
        a, b = F(-3, 4), F(1)
        for _ in range(10):
            vals.append(a if j == -1 else b)
            a, b = b, F(-3, 2) * b - a
        seq = vals[::2]
        for w in ([4, 3, 3, 4, 0], [64, 108, 97, 108, 64]):
            assert sum(k * v for k, v in zip(w, seq, strict=True)) == 0
            sq = sum(k * v**2 for k, v in zip(w, seq, strict=True)) / sum(w)
            assert (sq == F(1, 2)) == (w[-1] != 0)
            if w[-1]:
                cubic = sum(k * v**3 for k, v in zip(w, seq, strict=True)) / sum(w)
                assert cubic == (F(65813, 2097152) if j == 0 else F(10989, 262144))


def test_operator_on_all_inputs_and_sine_control():
    visits = m.a.layer_matrices()
    f, q, x, y = m.d.setup(visits)
    for weights in (m.LINEAR, m.QUADRATIC):
        for op in (x, y):
            accum = np.zeros_like(q)
            for k, w in enumerate(weights):
                u = np.linalg.matrix_power(f, k)
                accum += w * (u.conj().T @ op @ u)
            np.testing.assert_allclose(accum, q, atol=2e-14, rtol=0)

    # Prepare both independent oscillating directions at the same reference.
    omega = acos(-0.75)
    z = (x - q) / m.d.NORM
    sin_axis = (y - q - cos(omega) * (x - q)) / (-m.d.NORM * np.sin(omega))
    for phase in (0.3, 1.9):
        r = m.a.triple() / 26 + (np.cos(phase) * z + np.sin(phase) * sin_axis) / 52
        assert np.linalg.eigvalsh(r).min() > -1e-14
        for k in range(5):
            for j, op in enumerate((x, y)):
                actual = m.a.mean(r, op)
                predicted = (
                    4 / 13 + 16 * m.d.NORM * cos((2 * k - j) * omega - phase) / 52
                )
                assert abs(actual - predicted) < 1e-13
            r = f @ r @ f.conj().T
