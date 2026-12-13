"""Direct local checks, full charged word reduction and detector implementation."""

from fractions import Fraction as F
from itertools import product
import json

from . import coin, contrast, flight, meter
from .rule import Contact, full, strict, share, LOAD, Y, price


def test_payment_and_involutions():
    for a, b, x, z, r, q in product(
        range(7), range(7), range(-4, 5), range(6), (0, 1, 5, 18), (0, 1, 2)
    ):
        if q and 1 not in (LOAD[a], LOAD[b]):
            continue
        c = Contact(a, b, x, r, z, q)
        out = full(c)
        assert out.check() == c.check() and full(out) == c
        assert Y[a] % 3 == Y[b] % 3 or (out.z % 2) == z % 2 or {a, b} == {0, 6}
        if {a, b} == {0, 6}:
            outputs = strict(c)
            assert sum(amp * amp for _, _, _, amp in outputs) == F(1)
            for fresh, side, direction, _ in outputs:
                assert fresh.check() == c.check()
                if side is not None:
                    assert (fresh.credit, direction) == (
                        1 + 2 * (z % 2),
                        2 if a == 6 else -2,
                    )
    for a, b, p, q in product(range(7), range(7), range(4), range(4)):
        u, v = share(a, b, p, q)
        assert u + v == p + q and share(a, b, u, v) == (p, q)
        if (p, q) != (u, v):
            assert Y[a] == Y[b] and abs(p - q) == 1
    assert [price(k) for k in range(6)] == [0, 2, 1, 1, 1, 2]


def test_compressed_step_and_complete_detector():
    data = flight.apparatus()
    cap, v = flight.opening(data, 9, peer=4)
    for n, small in enumerate(coin.propagate(data)):
        # Independent sparse scheduling versus every contact of the original.
        v = flight.pass_once(
            v, data[1], cap, start=data[2][0, 4][0] + 1 if n == 0 else 0
        )
        direct = {coin.expand(w, data): a for w, a in small.items()}
        assert len(direct) == len(small)
        assert (
            sum(
                abs(v.get(w, 0) - direct.get(w, 0)) ** 2
                for w in v.keys() | direct.keys()
            )
            < 1e-23
        )
        for w in v:
            y = meter.analyzer(w, data)
            assert meter.analyzer(y, data) == w


def test_full_replay():
    data = flight.run()
    flight.check(data, json.loads(flight.OUT.read_text()))
    assert data["coverage"][-1] == [7660, 81, 1994]
    assert max(r["both_at_least_three"] for r in data["private_credit"]) == 0
    assert all(r["odd"] == 1 for r in data["funded"])
    assert all(r["odd"] == 0 for r in data["even"])
    assert min(r["odd"] for r in data["first_offer_at_0_4"][:16]) > 0.997
    assert data["first_offer_at_0_4"][15]["odd_at_least_three"] > 0.412


def test_contrast():
    d = flight.apparatus()
    record = json.loads(contrast.OUT.read_text())
    for peer in (3, 4):
        for name, active in (("free", False), ("paid", True)):
            actual = contrast.trial(d, peer, active, n=2)
            assert actual == record[str(peer)][name][:2]
            assert (actual[-1]["far"] == 0) == active


def test_pending_alternatives():
    d = flight.apparatus()
    for c in (None, 9, 81):
        caps, v = flight.opening(d, c)
        for _ in range(4):
            v = flight.pass_once(v, d[1], caps)
        for x in v:
            assert meter.analyzer(meter.analyzer(x, d), d) == x
        for _ in range(4):
            v = flight.pass_once(v, d[1], caps, reverse=True)
        ref = flight.opening(d, c)[1]
        assert (
            sum(abs(v.get(x, 0) - ref.get(x, 0)) ** 2 for x in ref.keys() | v.keys())
            < 1e-24
        )
