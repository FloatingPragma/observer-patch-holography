"""Independent three-place transfer, complement and receipt checks."""

import json
from itertools import product

import numpy as np

from . import echo as e


def test_snapshot():
    saved = json.loads((e.HERE / "result.json").read_text())
    assert saved == json.loads(json.dumps(e.run()))


def test_six_site():
    for u, r in zip(e.WORDS, [0, 0.5, 19 / 32, 0.75, 7 / 8, 1, -0.25], strict=True):
        mr, p, inside, mark = e.trial(u)
        assert abs(mr[0] @ [1, -1, 1] - r) < 1e-12
        assert np.max(abs(p[:2] - r * r * np.eye(2))) < 1e-12
        assert np.max(abs(inside[:4])) < 1e-12
        assert abs(p[4:, 0].sum() - (1 - r * r)) < 1e-12
        assert abs(p[2:4, 1].sum() - (1 - r * r)) < 1e-12
        if u == "01":
            assert abs(mark[0, 0] - 5 / 16) < 1e-12


def test_gaussian_calculation():
    identity = np.eye(3)
    S = [identity[[1, 0, 2]], identity[[0, 2, 1]]]
    gates = [(1 - 1j) / 2 * identity + (1 + 1j) / 2 * s for s in S]
    for n in range(9):
        for word in product((0, 1), repeat=n):
            U = identity
            for i in word:
                U = gates[i] @ U
            x = U[:, 0]
            ans = (U.conj().T @ S[0] @ U)[0, 0]
            mark = sum(abs(x) ** 2 * abs(S[0] @ x) ** 2)
            r, p = e.exact(word)
            assert abs(float(r) - ans) < 1e-14 and abs(float(p) - mark) < 1e-14
