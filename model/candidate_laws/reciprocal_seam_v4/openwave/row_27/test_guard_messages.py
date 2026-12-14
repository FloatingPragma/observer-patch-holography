"""Check the receiver, blind direction, inverse conditioning and held predictions."""

from cmath import exp
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations, product
import json
from math import cos, hypot, pi, sin

import numpy as np

from ...runner import check
from . import guard_messages as m


DATA = json.loads(m.OUT.read_bytes())


def independent(word, direction):
    # Work in path order. Rebuild each field by summing charges left of its cut.
    charge = (0, 1, 1, 1, 0, -3)
    v = {word: 1}
    ans = []
    for n in range(m.STOP[direction] + 1):
        dest = 4 if direction == 0 else 0
        ans.append(sum(abs(a) ** 2 for w, a in v.items() if w[dest] == 1))
        if n == m.STOP[direction]:
            return np.array(ans)
        active = ((1,), (0, 2), (3,))[n % 3]
        out = defaultdict(complex)
        for w, a in v.items():
            field = 0
            partial = {w: a}
            for k in range(4):
                field += charge[w[k]] - charge[word[k]]
                if k not in active:
                    partial = {
                        y: x * exp(-1j * field**2 / 108) for y, x in partial.items()
                    }
                    continue
                shift = charge[w[k + 1]] - charge[w[k]]
                detuning = ((field + shift) ** 2 - field**2) / 216
                g = pi / 4
                rate = hypot(detuning, g)
                common = exp(-1j * (field**2 / 108 + detuning + g))
                nxt = defaultdict(complex)
                for y, x in partial.items():
                    nxt[y] += (
                        x * common * (cos(rate) + 1j * detuning * sin(rate) / rate)
                    )
                    flipped = y[:k] + (y[k + 1], y[k]) + y[k + 2 :]
                    nxt[flipped] += x * common * 1j * g * sin(rate) / rate
                partial = nxt
            for y, x in partial.items():
                out[y] += x
        v = out


def test_receiver():
    check(m.read(), DATA)
    # Independent summation of all sharp histories and a direct dense check.
    expected = DATA["by_direction_opening_tag_count"]
    for d in (0, 1):
        for i, (private, shared) in enumerate(product(((0,), range(1, 6)), repeat=2)):
            for tag in (1, 2):
                trials = []
                for p, c, g, b in product(private, (4, 5), shared, (1, 2, 3)):
                    x, y = (tag, b) if d == 0 else (b, tag)
                    trials.append(independent((x, p, c, g, y), d))
                np.testing.assert_allclose(
                    np.mean(trials, axis=0), expected[d][i][tag - 1], rtol=0, atol=6e-13
                )
        for word in ((1, 0, 5, 3, 2), (2, 1, 4, 1, 1)):
            sector = m.Sector(m.EDGES, dict(zip(m.PATH, word, strict=True)), (0,) * 4)
            pos = sector.owners.index(m.PATH[-1] if d == 0 else m.PATH[0])
            native = sum(
                x for w, x in sector.distribution(m.STOP[d]).items() if w[pos] == 1
            )
            assert abs(native - independent(word, d)[-1]) < 1e-13


def det(a):
    total = 0
    for p in permutations(range(len(a))):
        v = (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])
        for row, col in zip(a, p, strict=True):
            v *= row[col]
        total += v
    return total


def exact_inverse_bound(matrix, limit):
    a = [[Q(str(x)) for x in row] for row in matrix]
    minors = [
        det([r[:j] + r[j + 1 :] for r in a[:i] + a[i + 1 :]])
        for i, j in product(range(4), repeat=2)
    ]
    assert sum(x * x for x in minors) < (limit * det(a)) ** 2


def test_blind_direction_and_calibration():
    bank = DATA["by_direction_opening_tag_count"]
    raw = np.vstack([np.array(s)[:, :, -1].T for s in bank])
    f, b, r, h = raw
    # Use the receipt decimals, restoring 12 places on subtracted columns.
    basis = np.vstack([np.ones(4), f - b, r - h]).round(12)
    assert min(basis[1:].flat) > 0.048
    mat = np.vstack([basis, m.J])
    exact_inverse_bound(mat, 528)
    exact_inverse_bound(np.vstack([basis, b]), 456)
    v = np.array(DATA["invisible_per_unit_j"])
    np.testing.assert_allclose(mat @ v, [0, 0, 0, 1], rtol=0, atol=2e-13)
    assert np.linalg.norm(v) < 3.15 and b @ v > 0.086 and h @ v > 0.027
    error = 528 * 6e-6 * 3.15 / (1 - 528 * 6e-6)
    assert error < 0.011
    initial, changed, _ = DATA["mixtures"]
    diff = np.subtract(changed["rates"], initial["rates"])
    assert max(abs(diff[::2] - diff[1::2])) < 1e-13
    assert min(changed["probabilities"]) - 0.04 * error > 0.059
    # The first forward orthogonal hit restores precisely the missing direction.
    decode = np.array(DATA["j_from_gains_and_forward_orthogonal"])
    np.testing.assert_allclose(decode @ np.vstack([basis, b]), m.J, rtol=0, atol=1e-13)


def test_without_receiver_arrival():
    bank = DATA["by_direction_opening_tag_count"]
    early = np.array([np.array(bank[d])[:, 0, n] for d, n in [(1, 2), (0, 3), (1, 5)]])
    exact_inverse_bound(np.vstack([np.ones(4), early]), 487)
    decoder = np.array(DATA["decoder"])
    assert np.sum(abs(decoder[0, 1:])) < 30
    assert max(np.sum(abs(decoder[1:, 1:]), axis=1)) < 3.33
    first = np.vstack([np.ones(4), early[:2]])
    w = np.array([-4.997700608407284, 9.9986307213409, 19.97785680682347])
    assert max(abs(w @ first - m.J)) < 2.2e-7
    # Equal time-two readings on 00/01 and a nonzero mixed difference
    # in the time-three reading preclude exact recovery with two inputs.
    assert early[0, 0] == early[0, 1] and early[0, 2] == early[0, 3]
    assert early[1] @ [1, -1, -1, 1] > 2.18e-8
    for record in DATA["mixtures"]:
        assert min(record["probabilities"]) > 0
        result = [m.J @ record["probabilities"], *record["rates"]]
        np.testing.assert_allclose(
            record["predicted_j_and_rates"], result, atol=2e-13, rtol=0
        )
        np.testing.assert_allclose(
            decoder @ np.r_[1, record["early"]], result, atol=2e-13, rtol=0
        )
