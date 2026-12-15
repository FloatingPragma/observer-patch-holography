"""Check both complete regional matrices in all 1680 words independently of cycles."""

import json
from fractions import Fraction

import numpy as np
import pytest

from . import matched_sources as m


def test_forecasts_and_one_scalar_control():
    record = m.report()
    assert json.loads(m.OUT.read_bytes()) == json.loads(json.dumps(record, default=str))
    assert record["determinant"] == Fraction(-4500145, 6473908224)
    frobenius2 = sum(x**2 for row in record["switch_matrix"] for x in row)
    assert record["determinant"] ** 2 > Fraction(128, 10000) ** 2 * frobenius2
    for name, target in m.TARGETS.items():
        row = record["trials"][name]
        assert sum(map(abs, row["Y1_Y3"])) == 1
        x, y = row["switch_slopes"]
        assert x * target[1] == y * target[0]
        assert x * target[0] + y * target[1] > 0
    x, y = record["trials"]["opposite"]["high_minus_low"]["switch"]
    assert x == -y == Fraction(900029, 972238848)
    assert x > Fraction(9, 10000)


def test_two_variances_predict_both_switches_only_in_the_declared_plane():
    source = json.loads(m.price.OUT.read_bytes())
    variance = m.sp.Matrix(source["variance_slopes"])[[0, 2], :]
    switch = m.sp.Matrix(source["switch_slopes"])[1:, :]
    rates = variance[:, [0, 2]]
    held = switch[:, [0, 2]]
    assert rates.det() == Fraction(-2806403, 2427715584)
    rule = m.sp.Matrix([[-6407831, -3627673], [1040691, -11236257]]) / 11225612
    assert rule * rates == held
    for visit, direction in enumerate(((-52349, 71168), (54119, 70528))):
        change = m.sp.Matrix(direction) / (8 * sum(map(abs, direction)))
        assert (rates * change)[visit] == 0
        assert all(held * change)
    extra = variance[:, :3].nullspace()[0]
    extra /= 8 * sum(map(abs, extra))
    assert not any(variance[:, :3] * extra)
    assert all(switch[:, :3] * extra)


def test_independent_full_triple_reconstruction():
    record = json.loads(m.OUT.read_bytes())
    columns, words, *_ = m.n.basis()
    frame = np.linalg.qr(columns)[0]
    # Use an orthonormal column frame and apply the gates directly to words.
    key = 3 ** np.arange(8, -1, -1)
    turns = []
    for edge in ("DG", "GH", "GI", "BC", "CD", "BF", "DE", "AB"):
        i, j = map(m.n.LABELS.index, edge)
        perm = words.copy()
        perm[:, [i, j]] = words[:, [j, i]]
        rows = np.searchsorted(words @ key, perm @ key)
        turns.append((np.eye(42) + 1j * (frame.T @ frame[rows])) / (1 + 1j))
    f = np.linalg.multi_dot(turns[::-1])
    changes = []
    for power in (f, f @ f @ f):
        y = (power + power.conj().T) / 2
        changes.append((y - y.trace() * np.eye(42) / 42) / 42)
    for region, name in enumerate(("GHI", "BFA")):
        here = [m.n.LABELS.index(x) for x in name]
        other = [i for i in range(9) if i not in here]
        u = np.zeros((27, 729, 42))
        u[words[:, here] @ [9, 3, 1], words[:, other] @ (3 ** np.arange(6))] = frame
        projected = [
            np.einsum("aik,bij,kj->ab", u, u, x, optimize=True) for x in changes
        ]
        ijk = np.arange(27).reshape((3, 3, 3))
        cycle = np.eye(27)[ijk.transpose(1, 2, 0).ravel()]
        expected = None
        for case in record["trials"].values():
            weights = [float(Fraction(v)) for v in case["Y1_Y3"]]
            d = sum(a * b for a, b in zip(projected, weights, strict=True))
            w = float(Fraction(case["switch_slopes"][region]))
            if not w:
                np.testing.assert_allclose(d, 0, atol=2e-15)
                continue
            assert np.trace(d @ cycle) == pytest.approx(-2 * w, abs=2e-15)
            assert np.trace(d[::13, ::13]) == pytest.approx(-w / 5, abs=2e-15)
            if expected is None:
                expected = d / w
            np.testing.assert_allclose(d, expected * w, atol=2e-15, rtol=0)
