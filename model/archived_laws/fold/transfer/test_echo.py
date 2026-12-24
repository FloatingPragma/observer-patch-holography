"""Check the transfer against the full prediction table and the matched packets."""

from fractions import Fraction as Q
from itertools import product
from math import log, sqrt
import json

from .. import architecture, play, relay, law
from .echo import HERE, X, Y, crossing, inspect
from .service import SIGNS, Z


def full(left, axis, s, h):
    table = play.initial((left, X))
    for q, r in (((Z, Z), s), ((axis, None), h)):
        assert law.dot(play.vector(table, q), q[0]) == 0
        table = play.after(table, q, r)
    right = play.vector(table, (None, X))
    assert table == play.initial((law.scale(h, axis), right))
    return right


def test_transfer_and_masks():
    for d, axis, s, h in product(
        (*law.axes, (Q(1, 3), Q(-2, 3), Q(2, 3))), (X, Y), SIGNS, SIGNS
    ):
        out = full(d, axis, s, h)
        combined = relay.combine(X, relay.orient(d, s))
        assert relay.combine(combined, relay.dual(relay.orient(axis, s), h)) == out
        x, y, z = d
        assert out == (
            (h * x, h * s * y, s * z) if axis == X else (h * y, -h * s * x, s * z)
        )


def test_loop_identity_and_exit():
    for t, s, h, u, v in product(SIGNS, repeat=5):
        original = law.scale(t, Y)
        result = full(full(original, Y, s, h), Y, u, v)
        assert result == law.scale(-h * u * v, original)
        result = full(full(original, X, s, h), X, u, v)
        assert result == law.scale(s * h * u * v, original)
    for s, h, u, v in product(SIGNS, repeat=4):
        parked = full(X, Y, s, h)
        assert full(parked, Y, u, v) == law.scale(-s * h * v, X)
        assert full(law.scale(-1, parked), Y, u, v) == law.scale(s * h * v, X)


def test_one_live_pair_and_receipts():
    records = json.loads(HERE.read_text())
    eps = sqrt(log(800) / 1024)
    for size, g in architecture.bind().items():
        rows = records[str(size)]["counts"]
        assert sum(r[-1] for r in rows) == 512
        assert all(r[2:4] == [1, -1] and r[5] == -1 for r in rows)
        for column in (0, 4):
            assert abs(sum(r[-1] for r in rows if r[column] == 1) / 512 - 0.5) <= eps
        a, b = [crossing(g, 399500000, parked, Y, False) for parked in (False, True)]
        assert a[:-1] == b[:-1] and a[-1][:2] == b[-1][:2]
        assert inspect(a, size)[1] == 1 and inspect(b, size)[1] == -1
