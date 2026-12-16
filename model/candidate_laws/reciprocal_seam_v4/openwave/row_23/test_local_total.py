"""All-outcome lower bounds and an independent registered replay."""

import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import local_total as lt

n = lt.n


def test_exact_schedule_obstructions():
    # If the first count is fixed, no amount of later reading suffices.
    for site in range(6):
        z = np.diag([w[site] // 4 for w in n.WORDS])
        for q in (n.Q, n.Q_AFTER):
            assert np.any(z @ q - q @ z)
    assert [lt.ranks(j, 5, 6) for j in range(1, 4)] == [[6, 7], [79, 80], [96, 97]]
    assert [lt.ranks(j, 6, 3) for j in range(1, 4)] == [[15, 16], [67, 68], [92, 93]]
    assert lt.ranks(3, 6, 4) == [197, 197]


def test_independent_registered_branch_replay():
    names = (1370901816, 1370901768, 1370899716, 1370899719, 1370899718, 1370899724)
    s = Sector(
        [(names[i], names[i + 1]) for i in (1, 3, 0, 2, 4)],
        dict(zip(names, (0, 4) * 3)),
        [-1] * 5,
    )
    perm = [s.words.index(tuple(w[names.index(i)] for i in s.owners)) for w in n.WORDS]
    gates = [expm(-1j * s._generator(g))[np.ix_(perm, perm)] for g in s.layers]
    scores = json.loads(lt.OUT.read_text())["scores"]
    assert len(scores) == len(lt.rule()) == 49
    assert [sum(len(t) == k for t in scores) for k in (2, 3, 4)] == [2, 13, 34]
    assert sum(max(a) - min(a) for a in scores.values()) < 1606
    full = lt.rule(full=True)
    assert len(full) == 91 and sum(max(a) - min(a) for a in full.values()) > 1723
    y = np.zeros_like(n.Q)
    for marks, exact in lt.rule().items():
        w = scores["".join(map(str, marks))]
        np.testing.assert_allclose(w, list(map(float, exact)), atol=1e-12, rtol=0)
        paths = [n.ID]
        for t in range(marks[-1] + 1):
            if t:
                paths = [gates[(t - 1) % 2] @ u for u in paths]
            if t in marks:
                paths = [
                    u * np.array([row[2] == v for row in n.WORDS])[:, None]
                    for u in paths
                    for v in (0, 4)
                ]
        for u, c in zip(paths, w + w[::-1], strict=True):
            y += c * u.conj().T @ u
    np.testing.assert_allclose(y, n.Q, atol=2e-10, rtol=0)
    for sign, expected in ((1, 3.5), (-1, 5.5)):
        v = lt.record("004044", sign)
        assert abs(v.conj() @ y @ v - expected) < 1e-9


def test_reading_every_count_destroys_the_contrast():
    e = lt.histories(3, range(7))
    a, b = [lt.record("004044", sgn) for sgn in (1, -1)]
    np.testing.assert_allclose(a @ e @ a, b @ e @ b, rtol=0, atol=1e-14)
    assert abs(a @ n.Q @ a - b @ n.Q @ b + 2) < 1e-12
