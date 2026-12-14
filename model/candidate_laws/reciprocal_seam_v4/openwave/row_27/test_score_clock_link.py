"""Check the clock control channels and the three measurements of the total."""

from fractions import Fraction as F
from itertools import product
import json
import numpy as np

from ..row_26 import central_record, one_visit
from . import score_clock_link as c

DATA = json.loads(c.OUT.read_bytes())


def test_each_clock_branch():
    # Two enrolled ports then two private memory slots. Keep all nine old
    # port inputs coherently as columns, even if one control tag equals the other.
    initial = np.eye(9).reshape(3, 3, 9)
    weights = np.zeros((9, 9), int)
    outcomes = np.zeros((2, 3, 3), int)
    for i, j in product(range(3), repeat=2):
        z = np.zeros((3, 3, 3, 3, 9), complex)
        z[:, :, i, j, :] = initial
        stored = z.transpose(2, 3, 0, 1, 4)
        visited = (stored + 1j * stored.swapaxes(0, 1)) / (1 + 1j)
        for a, b in product(range(3), repeat=2):
            # Read the two new colours, then swap each original back.
            restored = visited[a, b].reshape(9, 9)
            scalar = restored[0, 0]
            assert np.array_equal(restored, scalar * np.eye(9))
            assert scalar == c.TURN[3 * a + b, 3 * i + j]
            weight = int(2 * (scalar.real**2 + scalar.imag**2))
            weights[3 * i + j, 3 * a + b] = weight
            if weight:
                assert (a != i) == (b != j)
                if a != i:
                    assert (a, b) == (j, i)
                outcomes[int(a != i), a, b] += weight
    assert weights.tolist() == DATA["outcome_twice_probability"]
    # Either selection leaves the inner tag uniform once values are pooled.
    for axis in (1, 2):
        assert np.array_equal(outcomes.sum(axis=axis), [[4] * 3, [2] * 3])
    assert F(DATA["both_windows_both_links"]) == F(1, 81)


def test_what_survives():
    ids = 3 ** np.arange(5, -1, -1)
    x = np.eye(729)[:, ids]
    even, odd = (central_record.pulse_table(i)[0] for i in (2, 3))
    d = x @ ((odd - even) / 2) @ x.T
    after = (x + 1j * x[c.s.SWAP[2]]) / (1 + 1j)
    restored = after @ ((odd - even) / 2) @ after.conj().T
    np.testing.assert_allclose(restored, d, atol=1e-15, rtol=0)
    core = np.einsum("ijkilk->jl", d.reshape(9, 9, 9, 9, 9, 9))
    expected = np.zeros((9, 9))
    expected[1, 3] = expected[3, 1] = -1 / 6
    np.testing.assert_allclose(core, expected, atol=1e-15, rtol=0)


def test_terminal_matches():
    assert c.read() == DATA
    same = np.diff(np.indices((3,) * 6).reshape(6, -1), axis=0) == 0

    # Direct probabilities on the two signs of each superposition.
    def observed(v):
        hits = np.zeros(5)
        for basis in one_visit.bases():
            w = v
            for _ in range(6):
                w = (
                    (basis.conj().T @ w.reshape(3, -1))
                    .reshape(3, -1, v.shape[1])
                    .transpose(1, 0, 2)
                )
            hits += same @ (abs(w.reshape(v.shape)) ** 2).sum(axis=1) / 4
        return hits

    grid = np.arange(729).reshape((3,) * 6)
    ids = 3 ** np.arange(5, -1, -1)
    for case, (i, j), count in [
        ("memory", (ids[:3], ids[:2:-1]), 1),
        ("reset", (grid[:, :, 0, 1, :, :].ravel(), grid[:, :, 1, 0, :, :].ravel()), 81),
    ]:
        x, y = np.eye(729)[:, i], np.eye(729)[:, j]
        plus, minus = (x + y) / np.sqrt(2), (x - y) / np.sqrt(2)
        measured = []
        for step in range(6):
            delta = (observed(minus) - observed(plus)) / (6 * count)
            measured.append(1 / 3 + float(c.STEP) * delta)
            for edge in range(1 - step % 2, 5, 2):
                plus, minus = [
                    (v + 1j * v[c.s.SWAP[edge]]) / (1 + 1j) for v in (plus, minus)
                ]
        for k, row in enumerate(DATA[case]):
            actual = [measured[2 * k + j] for j in (0, 1, 3)]
            expected = [
                [float(F(x)) for x in values] for values in row["match_at_step"]
            ]
            np.testing.assert_allclose(actual, expected, atol=1e-14, rtol=0)
            assert row["Q_slope"] == "1/3"
    assert DATA["reset"][1]["site_slopes"][:3] == ["0", "1/8", "1/24"]
    assert DATA["reset"][0]["pressure_slopes"][:3] == ["0", "1/32", "3/32"]
    assert DATA["memory"][1]["pressure_slopes"] == ["0"] * 6
    assert DATA["memory"][1]["site_slopes"] == DATA["reset"][0]["site_slopes"]
