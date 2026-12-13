"""Integer compression rank, branch support and both observed clock directions."""

from itertools import product
import json
from math import log, pi
from pathlib import Path

import numpy as np

from ...runner import check
from . import overlap_rank as m

DOC = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_records_and_stress_moments():
    check(m.read(), DOC)
    assert DOC["area"] is DOC["proper_radius"] is DOC["stress_distribution"] is None
    for row in DOC["comparisons"]:
        w = row["draws"]
        p = 8 / (10 * w + 16)
        assert abs(row["slope"] - log((10 * w + 8) / 16)) < 1e-14
        a, b = row["even_odd_exterior_pass"]
        assert abs(a / b - (1 - p) / (2 * p)) < 1e-14
        assert abs((2 * a + b) / 3 - row["admission"]) < 1e-14
        for t in row["trials"]:
            x, y = [p + i / 412 for i in t["shift"]]
            np.testing.assert_allclose(t["odd"], [x, y], rtol=0, atol=1e-14)
            assert abs(3 - 4 * t["repeat"] - x) < 1e-13
            for silent, hit in t["radar_16_12"]:
                np.testing.assert_allclose(silent, [1 / 3] * 4, rtol=0, atol=1e-14)
                np.testing.assert_allclose(
                    hit,
                    [1 / 6 + x / 2, 1 / 3, 1 / 3, 1 / 4 + x / 4],
                    rtol=0,
                    atol=1e-14,
                )
        # Allow independent absolute errors on both raw return frequencies.
        for dx in (-8e-6, 8e-6):
            z = log((1 - p - dx) / (2 * (p + dx)))
            assert (pi * pi / 4 < z < 3 * pi * pi / 8) == (w == 19)


def rank_mod_101(rows):
    rows = rows.copy() % 101
    pivots = 0
    for col in rows.T:
        ids = np.flatnonzero(col[pivots:])
        if len(ids):
            r = pivots + ids[0]
            rows[[pivots, r]] = rows[[r, pivots]]
            lead = pow(int(col[pivots]), -1, 101) * rows[pivots] % 101
            rows[pivots + 1 :] = (
                rows[pivots + 1 :] - col[pivots + 1 :, None] * lead
            ) % 101
            pivots += 1
            if pivots == len(rows):
                break
    return pivots


def test_full_joint_response():
    # Clear the denominator of the projector removing the alternating triple.
    triples = list(product(range(3), repeat=3))
    vec = np.array(
        [(b - a) * (c - a) * (c - b) // 2 for a, b, c in triples], dtype=np.int64
    )
    pr = 6 * np.eye(27, dtype=np.int64) - np.outer(vec, vec)
    assert np.array_equal(pr @ pr, 6 * pr)
    basis = np.eye(81, dtype=np.int64).reshape(81, 9, 9)
    i = np.eye(3, dtype=np.int64)
    rows = np.array(
        [(pr @ x @ pr).ravel() for e in basis for x in (np.kron(i, e), np.kron(e, i))]
    )
    assert rank_mod_101(rows) == 153


def test_both_mixed_branches_needed_and_sufficient():
    visits = m.a.layer_matrices()
    f, q, x, y = m.d.setup(visits)
    s, low, high = m.d.branches(f)
    lo, hi = 8 * low, 8 * high
    for z in (lo, hi):
        allowed = np.eye(27) - z
        np.testing.assert_allclose(allowed @ (x - y) @ allowed, 0, rtol=0, atol=2e-14)
    assert np.linalg.norm(lo @ (x - y) @ hi) > 1
    # Check the upper bound for combinations of whole phases through 19
    # via the extremal mean and a construction reaching that mean.
    assert abs(np.trace(lo @ q) + np.trace(hi @ q) - 8) < 1e-13
    for n in range(1, 20):
        p = 8 / (10 * n + 16)
        assert (log((1 - p) / (2 * p)) >= pi * pi / 4) == (n == 19)
    assert log((1 - 4 / 103) / (8 / 103)) < 3 * pi * pi / 8
    for k in (0, 1):
        w = m.a.pair(19 * 10 * s + lo + hi, k) / 57
        np.testing.assert_allclose(
            w, (11 / 19) * m.a.EVEN + (8 / 171) * m.a.ODD, rtol=0, atol=1e-14
        )
