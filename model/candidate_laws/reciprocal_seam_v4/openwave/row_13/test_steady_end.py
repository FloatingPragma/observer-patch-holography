"""Two local labels, with a direct integer check in the complete colour basis."""

from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from . import steady_end as e
from .test_steady_pair import form


def test_shared_and_rotated_charts():
    labels = sorted(set(permutations((1, 1, 2, 2, 3, 3))))

    def determinant(t):
        if len(set(t)) < 3:
            return 0
        return (-1) ** sum(a > b for a, b in combinations(t, 2))

    def column(pair):
        a = [0, *pair]
        b = sorted(set(range(6)) - set(a))
        return [
            determinant([x[i] for i in a]) * determinant([x[i] for i in b])
            for x in labels
        ]

    basis = np.array([column(pair) for pair in combinations(range(1, 6), 2)]).T
    assert Matrix(basis.tolist()).rank() == 5
    flip = [labels.index(x[:4] + x[4:][::-1]) for x in labels]
    same = np.array([x[4] == x[5] for x in labels])
    cyclic = np.array([x[4] == x[5] % 3 + 1 for x in labels])
    np.testing.assert_array_equal(
        4 * basis[same].T @ basis[same], basis.T @ (basis + basis[flip])
    )
    np.testing.assert_array_equal(
        2 * basis[cyclic].T @ basis[cyclic], basis[~same].T @ basis[~same]
    )
    assert (basis[same, 0] == 0).all() and (basis[cyclic, 0] ** 2).sum() == 18


def test_two_holders():
    raw = json.loads(Path(e.__file__).with_suffix(".json").read_bytes())
    e.verify(e.read(), raw)
    assert len(raw["probes"]) == 4
    for item in raw["probes"]:
        a, b = np.linalg.eigvalsh(form(item["same"]))
        assert a - 12e-6 > 0.1562 and a + 12e-6 < 0.157 < 0.1647 < b - 12e-6
        assert np.linalg.eigvalsh(form(item["cyclic"]))[-1] + 12e-6 < 0.149
    assert len(raw["limits"]) == 12
    for lag, row in enumerate(raw["limits"]):
        assert row["neutral"] + 1e-5 < 0.061
        if lag <= 7:
            assert row["neutral"] < 1e-20
        if lag <= 8:
            assert row["ranks"] + 1e-5 < 0.0835
        if lag <= 4:
            assert row["ranks"] < 1e-20
    assert raw["earlier"] / raw["unit"] > 0.1645
    # Exact backward support, for staggered release and any unmeasured waits.
    support = {8, 9}
    for lag in range(1, 8):
        for k in e.s.LAYERS[(1 - lag) % 4]:
            if support.intersection((k, k + 1)):
                support.update((k, k + 1))
        assert min(support) >= (7 if lag <= 4 else 6)
