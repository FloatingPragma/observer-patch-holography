"""Certify a local source and test the returned means from delivered signs."""

from fractions import Fraction as Q
from itertools import product
from math import log, sqrt
import json

from .. import play, law, relay
from .service import X, Y, Z, SIGNS
from . import source


def transfer(incoming, receiver, s, h, d=X):
    t = play.initial((incoming, receiver))
    p = 1
    for q, r in (((Z, Z), s), ((d, None), h)):
        m = law.dot(play.vector(t, q), q[0])
        p *= Q(1 + r * m, 2)
        if not p:
            return 0, None
        t = play.after(t, q, r)
    right = play.vector(t, (None, X))
    assert t == play.initial((law.scale(h, d), right))
    joined = relay.combine(receiver, relay.orient(incoming, s))
    assert right == relay.combine(joined, relay.dual(relay.orient(d, s), h))
    return p, right


def test_preparation_is_a_delivered_measurement():
    for d, s, h in product(source.SOURCES, SIGNS, SIGNS):
        u, v, w = d
        assert transfer(X, X, s, h, d) == (Q(1, 4), (h * u, -s * h * v, s * h * w))


def test_unconditional_and_signed_response():
    for r, d in product(
        (*law.axes, (-1, 0, 0), run_tilt()), (*source.SOURCES, Z, run_tilt())
    ):
        x, y, z = r
        u, v, w = d
        totals = [0] * 3
        signed = [0] * 3
        for s, h in product(SIGNS, repeat=2):
            p, out = transfer(r, d, s, h)
            assert p == Q(1 + s * w * z, 4)
            if p:
                for j, sign in enumerate((h, h * s, s)):
                    totals[j] += p * sign * out[j]
                    signed[j] += s * p * sign * out[j]
        assert totals == [u * x, u * y, z]
        assert signed == [-v * y, v * x, w]


def run_tilt():
    return Q(2, 3), Q(-2, 3), Q(1, 3)


def test_registered_means():
    files = [json.loads(path.read_text()) for path in (source.LOCAL, source.HELD)]
    eps = sqrt(2 * log(9600) / 512)
    for size in ("20", "80"):
        for i, d in enumerate(source.SOURCES):
            local, remote = (x[size]["counts"][i] for x in files)
            assert all(sum(c) == 512 for c in local + remote)
            for j, target in enumerate(d):
                observed = source.contrast(local[j], False)
                ordinary = source.contrast(remote[j], False)
                restored = source.contrast(remote[j], j > 0)
                assert abs(observed - target) <= eps
                assert abs(ordinary - (target if j == 0 else 0)) <= eps
                assert abs(restored - target) <= eps
                assert abs(restored - observed) <= 2 * eps
            z = source.contrast(remote[2], True)
            if i == 1:
                assert z > eps
            else:
                assert abs(z) <= eps
