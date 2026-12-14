"""Audit pooled sources, individual tag deliveries and the finite horizon."""

from fractions import Fraction as F
from itertools import product
import json
import numpy as np

from . import flag_clock as c

DATA = json.loads(c.OUT.read_bytes())


def test_live_delivery_and_erasure():
    # Propagate the four two-site flag inputs, retaining the complementary branch.
    eye = np.eye(9)
    swap = eye[np.arange(9).reshape(3, 3).T.ravel()]
    u = (eye + 1j * swap) / (1 + 1j)
    local = [np.diag([0.5, 0.5, 0]), np.diag([0, 0, 1])]
    for a, b in product(range(2), repeat=2):
        v = np.kron(local[a], local[b])
        w = np.kron(local[b], local[a])
        y = u @ v @ u.conj().T
        if a == b:
            assert np.array_equal(y, v)
            continue
        keep = np.diag(v) > 0
        dephased = y * (keep[:, None] == keep[None, :])
        assert np.array_equal(dephased, (v + w) / 2)
        for bit in (0, 1):
            # A donor sets one colour. A receiver counts only a confirmed
            # 3-to-other transition on its own site.
            start, finish = ([bit, 2], [2, bit]) if b else ([2, bit], [bit, 2])
            initial = 3 * start[0] + start[1]
            final = 3 * finish[0] + finish[1]
            hits = np.diag(w) > 0
            out = u[:, initial] * hits
            assert np.array_equal(out, (1 + 1j) / 2 * eye[final])
            assert not (eye[:, initial] * hits).any()


def test_fixed_count_and_central_sources():
    # Every computational word, using the actual direct local score after A
    # and a new copy for each isolated analyser. Preserve off-diagonals for J.
    words = np.indices((3,) * 6).reshape(6, -1)
    n = (words == 2).sum(axis=0)
    z = np.eye(729)

    def odd(edge, x):
        return (x - x[c.s.SWAP[edge]]) / 2

    slots = [odd(0, z), odd(0, z), odd(4, z), odd(4, z)]
    for j in range(1, 5):
        active = j if j % 2 else j - 1
        idle = 2 * j - 1 - active
        w = (z + 1j * z[c.s.SWAP[active]]) / (1 + 1j)
        slots += [odd(active, z), odd(idle, w), odd(idle, w)]
    diagonal = sum((abs(x) ** 2).sum(0) for x in slots)
    ids = 3 ** np.arange(5, -1, -1)
    derivative = -sum(np.vdot(x[:, ids], x[:, ids[::-1]]) for x in slots) / 6
    assert np.isclose(derivative, 1 / 3) and not n[ids].any()
    for k, row in enumerate(DATA["sectors"]):
        mask = n == k
        flag = np.mean(words[0, mask] == 2)
        r = np.mean((words[0, mask] != 2) & (words[1, mask] == 2)) / 2
        score = np.mean(diagonal[mask])
        assert abs(score - float(F(row["Q_reference"]))) < 1e-13
        assert abs(score - (4 + 24 * r - 4 * flag)) < 1e-13
        assert abs(r - float(F(row["directed_crossing_per_sweep"]))) < 1e-13
        delta = derivative / mask.mean() if k == 0 else 0
        assert abs(delta - float(F(row["Q_slope"]))) < 1e-13


def test_bounds_and_live_control():
    assert c.read() == DATA
    assert F(DATA["conditional_failure_upper"]) < F(43, 10**9)
    assert F(DATA["overall_success_lower"]) > F(91, 100)
    _, first, last = DATA["windows_start"]
    assert last - (first + c.WINDOW - 1) == c.SPAN
    # Independent recursion on the local edges. A selected crossing is
    # absorbing. Equal flags count as two ways of remaining in place.
    for direction, row in zip(c.DIRECTIONS, DATA["missing_crossing"], strict=True):
        a, b = direction
        law = np.ones(64)
        words = np.array(c.FLAGS)
        n = words.sum(axis=1)
        for _ in range(c.BLOCK):
            for edge in (3, 1, 4, 2, 0):
                w = words.copy()
                w[:, [edge, edge + 1]] = w[:, [edge + 1, edge]]
                shifted = law[w @ (2 ** np.arange(5, -1, -1))]
                if edge == min(a, b):
                    shifted[words[:, a] < words[:, b]] = 0
                law = (law + shifted) / 2
        expected = [int(np.ceil(1e9 * max(law[n == k]))) for k in range(1, 6)]
        assert expected == row["upper_per_count_1e9"]
