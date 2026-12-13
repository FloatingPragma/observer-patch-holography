"""Check the independent null, matched controls and short-distance defect."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import pair_reference as r


def test_replay_and_tolerances():
    data = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
    check(r.read(), data)
    err, prep = 1e-6, r.w.PREPARATION
    assert data["duration_ceiling"] < 2.2
    assert data["defect_row_units_16"] == 126
    for t in data["trials"]:
        z = complex(*t["returned"])
        assert (2 * np.sqrt(t["matched_minus"]) + 2 * prep) ** 2 + 4 * err < r.DELTA**2
        q = 2 * r.p.WEIGHT * t["sign_minus"]
        assert abs(t["score"] - (2 * (1 - z.real) - 1.5 * z.imag - q)) < 1e-12
        bound = t["score"] - 2 * (28 + 2.5) * prep - (598 + 7) * err
        assert bound > 0.79 and bound * 16 / 126 > 0.1
        other = t["independent"]
        y = complex(*other["returned"])
        assert abs(y - z) < 3e-9
        assert sum(other["parts_per_ten_million"]) == 10**7
        assert other["q"] > 4.77 and 2.07 < other["duration"] < 2.08


def test_all_single_lines_and_pairs():
    u, odd, q = r.independent()
    x = -np.angle(u)
    assert min(x) > -1e-12 and max(x) <= np.pi and min(np.diff(x)) > 1e-5
    price = 2 * odd.sum(0)
    np.testing.assert_allclose(
        price, 2 - 2 * np.cos(x) / (1 + np.sin(x)), atol=1e-12, rtol=0
    )
    z = u[:, None] * u
    assert np.max(2 * (1 - z.real) - 1.5 * z.imag - q[:, None] - q) < 1e-11
    assert np.max(price[:, None] + price - 8 / 3 - 40 / 9 * abs(z - r.TARGET)) <= 0


def test_integer_defect():
    for n in (6, 10, 16, 200):
        m = r.defect(n)
        assert (m - m.conj().T).nnz == 0
        assert r.verify_defect(n) <= 126
    # At six positions check the actual two-particle violation operator
    # against the independent compression in the full ordered basis.
    n = 6
    a, b = [r.w.kick.layer(n, j).toarray() for j in (0, 1)]
    v = b @ a
    q = a.conj().T @ r.p.operators(n)[1] @ a
    h = (1 - 0.75j) * v
    score = 2 * np.eye(len(v)) - h - h.conj().T - q
    assert np.linalg.eigvalsh(score).max() > 0.1
    assert np.linalg.eigvalsh(score - r.defect(n).toarray()).max() < 1e-12
