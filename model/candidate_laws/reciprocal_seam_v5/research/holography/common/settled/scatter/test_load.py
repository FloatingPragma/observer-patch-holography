"""Independent dyadic check on four homes and replay of the World comparison."""

import json
from itertools import combinations

import numpy as np

from ..journey.test_readings import assert_same
from . import load


def test_exact_four_home_response():
    # No Sector or matrix exponential. On the six two-occupation words
    # use exact binary rationals for the exchange and both arm inputs.
    basis = tuple(combinations(range(4), 2))
    eye = np.eye(6)
    gates = []
    for i, j in ((0, 1), (1, 2), (2, 3)):
        perm = {i: j, j: i}
        swapped = [basis.index(tuple(sorted(perm.get(x, x) for x in b))) for b in basis]
        gates.append(((1 - 1j) * eye + (1 + 1j) * eye[:, swapped]) / 2)

    def act(word, a):
        for edge in word:
            a = gates[edge] @ a
        return a

    # Both columns omit the common factor 1/sqrt(2) for the even load.
    parent = np.array([[int(i in b and b != (0, 1)) for i in range(2)] for b in basis])
    assert np.array_equal(parent.T @ parent, 2 * np.eye(2))
    odd = np.array([[1, -1], [-1, 1]])
    cost = (eye - gates[2]) / (1 + 1j)
    db_cost = (eye - gates[0]) / (1 + 1j)
    z = np.array(
        [(int(0 in b) - int(1 in b)) * (int(3 in b) - int(2 in b)) for b in basis]
    )
    counts = []
    for setting, sign in (("send", 1), ("keep", -1)):
        prefix = load.PREFIX[setting]
        counts.append(sorted(prefix + load.END))
        m = act(prefix, parent)
        c = act((2, 2, 2), m)
        assert np.array_equal(c.conj().T @ np.diag(z) @ c, sign * odd)
        out = act(load.END, m)
        assert np.array_equal(out.conj().T @ cost @ out, (1 + sign) * odd / 2)
        assert np.array_equal(out.conj().T @ (cost + db_cost) @ out, odd)
        assert np.array_equal((out * out.conj()).sum(axis=1), [0, 1, 1, 1, 1, 0])
    assert counts[0] == counts[1]


def test_word_and_receipt():
    report = load.run()
    assert_same(report, json.loads((load.HERE / "load.json").read_text()))
    assert (
        report["word_sha256"]
        == "57b5ebc92ba539315e063a56cd82cb53417efbe02d5e32f0f07cd96dc185420f"
    )
    xz = report["results"]["first_word_XZ"]
    load.check(xz["selected_odd_mass"], 7865 / 65536)
    for bank in report["results"].values():
        assert sum(bank["initial_odd_even"]) == load.N
        for row in bank["settings"].values():
            assert all(sum(v) == load.N for v in row.values() if isinstance(v, list))
        assert bank["settings"]["keep"]["AC_odd_even"][3] == 0
