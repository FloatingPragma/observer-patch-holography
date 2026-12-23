"""Check the signed inverse against branch enumeration and independent returns."""

from fractions import Fraction as Q
from itertools import product
from math import prod, log, sqrt
import json

from .. import relay, law
from . import ring
from .inverse import PAIRS, infer, window, contrasts
from .service import SIGNS, X


def test_independent_expansion():
    # Four prepared receivers with both turns and polar biases. Group by
    # measured cumulative sign. Release signs fixed positive since the
    # chart correction cancels them.
    settings = ring.settings((1, -1))
    for a, b in (((1, -1, 1, -1), (-1, 1, 1, -1)), ((-1, 1, -1, 1), (1, 1, -1, 1))):
        opening = tuple(v for pair in zip(a, b, strict=True) for v in pair)
        poles = [
            relay.combine(X, relay.dual(relay.orient(d, s), h))
            for d, s, h in zip(settings, a, b, strict=True)
        ]
        total = [Q(0)] * 21
        for signs in product(SIGNS, repeat=5):
            prob = Q(1)
            data = X
            packet = opening
            for s, pole in zip(signs, poles + [X], strict=True):
                prob *= Q(1 + s * data[2] * pole[2], 2)
                data = relay.combine(pole, relay.orient(data, s))
                packet += s, 1
            j = 0
            for axis, mean in zip(
                ("X", "Y", "Z", "pairs"), (*data, data[0]), strict=True
            ):
                for answer in SIGNS:
                    values = contrasts((*packet, answer), axis)
                    for k, v in enumerate(values):
                        total[j + k] += v * prob * Q(1 + answer * mean, 2)
                j += len(values)
        u, v, w = zip(*settings, strict=True)
        other = lambda *indices: prod(x for j, x in enumerate(u) if j not in indices)
        assert total == [
            prod(u),
            *(v[i] * other(i) for i in range(4)),
            *w,
            *(v[i] * v[j] * other(i, j) for i, j in PAIRS),
            *(w[i] * w[j] for i, j in PAIRS),
        ]


def test_frozen_intervals():
    for n in (3072, 1536, 512):
        assert window(0, n)[1] >= sqrt(2 * log(13200) / n)
    training = json.loads(ring.FIT.read_text())
    held = json.loads(ring.HELD.read_text())
    assert training.keys() == held.keys() == {"20", "80"}
    for size, report in training.items():
        inferred, pairs = infer(report["sums"])
        reserved = held[size]
        assert report["selector"] == reserved["selector"]
        assert report["opening"] == reserved["opening"]
        assigned = ring.settings(report["selector"])
        active = [i for i, d in enumerate(assigned) if d != X]
        observed, *local = reserved["sums"]
        assert len(local) == 12 and len(observed) == 12
        for i, d in enumerate(assigned):
            found = any(lo > 0 or hi < 0 for lo, hi in inferred[i][1:])
            assert found == (i in active)
            if found:
                low, high = inferred[i][1]
                assert low > 0 if d[1] > 0 else high < 0
            for k, (lo, hi) in enumerate(inferred[i]):
                assert lo <= d[k] <= hi
                a, b = window(local[3 * i + k][0] / 512, 512)
                assert a <= hi and b >= lo
        for k, ((lo, hi), value) in enumerate(zip(pairs, observed, strict=True)):
            a, b = window(value / 1536, 1536)
            assert a <= hi and b >= lo
            if list(PAIRS[k % 6]) == active:
                assert a > 0 or b < 0
