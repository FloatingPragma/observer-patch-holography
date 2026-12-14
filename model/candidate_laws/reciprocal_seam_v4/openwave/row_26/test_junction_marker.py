"""Exact filter identities, phase control and limits of the support."""

import json
import numpy as np

from . import junction_marker as m
from .history_check import compare

DATA = json.loads(m.OUT.read_bytes())
BANK = m.integer_bank()
TOTAL = BANK.reshape(24, 5, -1).sum(axis=1)
K = np.array(m.COMMON, dtype=object) @ TOTAL[:21]
MASS = sum(m.COMMON)


def rank(matrix):
    return len(m.j.reduce_mod(matrix % 101, 101)[1])


def test_time_filter():
    # A shift fixes this normalized temporal average of the actual D.
    assert MASS == 321489 and np.array_equal(
        K, np.array(m.COMMON, dtype=object) @ TOTAL[1:22]
    )
    assert rank(TOTAL[:21]) == 21
    a, b, c = m.COMMON[:3]
    assert a > 0 > b and b * b > a * (a + c)
    assert min(m.SMOOTH) > 0 and sum(m.SMOOTH) == 8 * MASS
    assert np.array_equal(np.array(m.SMOOTH, dtype=object) @ TOTAL, 8 * K)


def test_signed_and_positive_contact_filters():
    assert rank(BANK[:22]) == 22 and rank(np.vstack((BANK[:22], K))) == 23
    signed = np.array(DATA["signed_weights"], dtype=object)
    assert sum(signed) == 5 * DATA["divisor"]
    assert 11907 * sum(abs(signed)) == 675292 * DATA["divisor"]
    assert np.array_equal(MASS * (signed @ BANK[:24]), DATA["divisor"] * K)
    w = np.zeros(44, dtype=object)
    for count, edge, a in DATA["tickets"]:
        assert 1 <= count <= 26 and (count - 1) % 3 == m.PHASE[edge] and int(a) > 0
        w[5 * ((count - 1) // 3) + edge] += int(a)
    den = int(DATA["total"])
    assert den == sum(w)
    assert np.array_equal(5 * MASS * (w @ BANK[:44]), den * K)
    # Real and imaginary blocks flattened in row order.
    dual = np.array(
        [
            [0, -4, 0, 91, 530, -348],
            [0, 0, 104, 63, 0, -206],
            [0, 0, 54, 0, -121, 0],
            [0, 0, 0, -28, -117, 297],
            [0, 0, 0, 0, 0, 188],
            [0, 0, 0, 0, 0, 177],
            [0, 0, 37, 79, 0, 0],
            [0, 0, 7, 0, 0, 61],
            [0, 0, 0, 135, 0, 0],
            [0, 0, 0, 0, 125, 0],
            [384, 412, 0, 0, 0, 0],
            [66, 0, 0, 0, 169, 0],
        ],
        dtype=object,
    ).ravel()
    assert min(BANK[:42] @ dual) * 5 > 3 * 2**120
    assert K @ dual < -MASS * 2**120


def test_native_repeats_and_phase_controls():
    compare(
        m.read(),
        DATA,
        ("first_24", "signed", "first_total", "price", "repeats", "pooled", "by_sweep"),
    )
    cases = DATA["cases"]
    _, _, starts = m.positions()
    for tag, r in cases.items():
        v = starts[tag]
        # Convert integer operator to float just here for the native comparison.
        price = K.astype(float).reshape(2, 6, 6) / (MASS * 2.0**120)
        want = np.vdot(v, (price[0] + 1j * price[1]) @ v).real
        assert abs(want - r["price"] / m.UNIT) < 1e-10
        assert abs((15 - 20 * r["pooled"] / m.UNIT) - want) < 2e-9
    p, q = cases["plus_i"], cases["minus_i"]
    assert p["first_24"][:5] == q["first_24"][:5]
    assert p["pooled"] - q["pooled"] > 0.00276 * m.UNIT
    assert cases["480"]["price"] == cases["482"]["price"]
    assert cases["480"]["first_total"] != cases["482"]["first_total"]


def test_second_marker_breaks_translation():
    # Direct native evolution on the larger inventory, with the same calendar.
    sector, words = m.j.sector_data((2, 2, 1, 1, 1, 1))
    tags = DATA["tickets"]

    def estimate(offset):
        value = 0
        for count, edge, w in tags:
            before = sector.evolve(count - 1 + offset)
            a, b = m.j.EDGES[edge]
            swap = np.arange(6)
            swap[a], swap[b] = b, a
            perm = m.j.table(words, [swap])[0]
            value += int(w) * (1 - np.vdot(before, before[perm]).real) / 2
        return 5 * value / int(DATA["total"])

    assert 0.79358 < estimate(0) < 0.79360
    assert 0.74149 < estimate(3) < 0.74151


def test_all_colour_receiver_on_same_six_modes():
    # Independently evaluate the parent receiver on the full coherent sector.
    j = m.j
    data = json.loads(j.CAL.read_bytes())
    _, words = j.sector_data((2, 1, 1, 1, 1, 1))
    words = words[np.where(words == 2)[1].argsort()]
    u, _ = j.operator(words)
    p, size, _, _ = j.basis(6, j.EDGES)
    labels = np.eye(6)[j.table(words, p[size <= 5])]
    w = np.array(data["weights"]) / data["scale"]
    g = np.zeros_like(u)
    for k in reversed(range(4)):
        g = u.conj().T @ g @ u + np.einsum("i,ijk->jk", w[0, k] + 1j * w[1, k], labels)
    x, y = K.astype(float).reshape(2, 6, 6) / (MASS * 2.0**120)
    assert np.linalg.norm((g + g.conj().T) / 2 - x - 1j * y) < 5e-11
