"""Independent first-order c2 and placement checks for the three-bit test."""

import json
from fractions import Fraction

import numpy as np
from scipy.sparse import csr_matrix

from . import pace_light as p


def test_replay():
    stored = json.loads((p.d.w.HERE / "pace_light.json").read_text())
    assert json.loads(json.dumps(p.report())) == stored
    assert stored["wrong_survey_count"] == 4
    assert len(stored["route_checks"]) == 12
    assert [stored["route_checks"][s]["first"] for s in p.KEY] == [2, 1, 2]
    rows = stored["all_pairs"]
    assert [sum(e["first"] == i for e in rows.values()) for i in (1, 2, 3)] == [
        30,
        14,
        1,
    ]
    assert (
        min(Fraction(r["squared_norm"]) for r in rows.values())
        > Fraction(18, 1000) ** 2
    )
    assert rows["16"]["first"] == 3 and rows["6W"]["first"] == rows["1X"]["first"] == 1


def test_integer_update():
    _, C, A, m, _ = p.d.window(radius=2)
    P = p.d.components(m, C)
    mat = csr_matrix(C)
    # Scale both fields by (9*60) each iteration. Fresh initial B scaled by 60.
    w = 60 // np.array(A)
    assert (w * np.array(A) == 60).all()
    B = P.T * w[:, None]
    E = np.zeros((C.shape[0], 30), dtype=np.int64)
    n = 60
    full = p.evidence()[2]
    for Z, r in full:
        B = 540 * B - 3 * w[:, None] * (mat.T @ E)
        E = 540 * E + mat @ (B // 3)
        n *= 540
        assert n % r == 0
        np.testing.assert_array_equal(E[m[:, 0]] * m[:, 1, None], Z * (n // r))


def test_placement_check():
    # A difference of stopped X-rooted tree placements on the first
    # link gives a second preparation. Test both directions independently.
    U = p.d.history(radius=1)[3]
    for row in p.evidence()[1].values():
        for path in (row["path"], row["path"][::-1]):
            a, b, _, e = map(p.N.index, path)
            k = next(
                i + 1
                for i, (M, _) in enumerate(U)
                if np.any(M[3 * e : 3 * e + 3, a] - M[3 * e : 3 * e + 3, b])
            )
            assert k == row["first"]


def test_advance():
    # Lower bound on a *common* advance, with no other fitted delays.
    # Linear after squaring, so enclosing endpoints suffice.
    for h in (Fraction(346, 10_000), Fraction(358, 10_000)):
        x2 = 4 - 3 * h
        z2 = 16 - 15 * h
        assert 20_067**2 * x2 > 10_067**2 * z2
        assert 20_070**2 * x2 < 10_070**2 * z2


def test_blindness():
    charts = list(p.atlas())
    for i in range(3):
        keys = [s for j, s in enumerate(p.KEY) if i != j]
        assert len({tuple(w[s] for s in keys) for w, _ in charts}) == 4
    rng = np.random.default_rng(125)
    amps = p.evidence()[2]
    for path in p.routes():
        a, _, _, b = path
        for M, _ in amps[:1]:
            X = p.block(M, a, b)
            h, g = (
                np.eye(3, dtype=int) + np.triu(rng.integers(-5, 6, size=(3, 3)), 1)
                for _ in range(2)
            )
            assert np.any(h @ X @ g) == np.any(X)
            assert X.sum() == 0
