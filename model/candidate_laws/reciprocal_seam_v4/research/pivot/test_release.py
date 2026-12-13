"""Cross-check the sparse scheduler against every physical holder operation."""

from collections import defaultdict
import json
import pytest
from ...runner import check
from ..pivot_gate.circuit import Word, circuit
from .release import FIXED, OFFSET, apparatus, partner, launch, destination, sweep
from .experiment import OUT, run, read
from .winding import direct, energy, dwell


def literal(data, v, equal):
    _, slots, _, _, order = data
    for m, x, y in order:
        out = defaultdict(complex)
        i, s = slots[x, m]
        j, t = slots[m, y]
        for (u, c, f), a in v.items():

            def stock(h):
                return 4 if h == u else 5 if h == c else 0

            w = Word(
                stock(x), stock(m), stock(y), s * (f[i] - OFFSET), t * (f[j] - OFFSET)
            )
            terms = circuit(w)
            if equal and any(z.f**2 + z.g**2 != w.f**2 + w.g**2 for z in terms):
                terms = {w: 1}
            for z, b in terms.items():
                at = {z.left: x, z.middle: m, z.right: y}
                field = bytearray(f)
                field[i], field[j] = OFFSET + s * z.f, OFFSET + t * z.g
                out[at.get(4, u), at.get(5, c), bytes(field)] += a * b
        v = {w: a for w, a in out.items() if a}
    return v


@pytest.mark.parametrize("equal,peer", [(False, 4), (True, 4), (True, 3)])
def test_complete_schedule(equal, peer):
    data = apparatus()
    g, slots, _, _, order = data
    assert max(dict(g.degree()).values()) <= 3 and len(order) == 178
    v = launch(data, peer)
    for _ in range(2):
        z = sweep(data, v, equal=equal)
        assert literal(data, v, equal) == z
        back = sweep(data, z, reverse=True, equal=equal)
        assert (
            max(abs(v.get(w, 0) - back.get(w, 0)) for w in v.keys() | back.keys())
            < 1e-13
        )
        for u, c, f in z:
            div = defaultdict(int)
            for (a, _), (k, s) in slots.items():
                div[a] += s * (f[k] - OFFSET)
            assert {i: q for i, q in div.items() if q} == {
                c: -3,
                **dict.fromkeys(FIXED, 1),
            }
        v = z


def test_common_sign_and_equal_price_counterexample():
    data = apparatus()
    _, slots, _, _, order = data
    for w in sweep(data, launch(data)):
        p = partner(w, slots)
        assert partner(p, slots) == w
        for args in order:
            z = destination(w, slots, *args)
            assert destination(z, slots, *args) == w
            assert destination(p, slots, *args) == partner(z, slots)
    v = launch(data)
    assert read(data, sweep(data, v))["odd"] == 1
    assert read(data, sweep(data, v, equal=True))["odd"] < 1


def test_ring():
    stops = (1, 2, 4, 8, 16)
    for row, phased in zip(dwell(stops, 0), dwell(stops), strict=True):
        n = row["periods"]
        w, ms = energy(n)
        assert float(ms) >= n * n * (1 - 2 ** (-0.5))
        assert row["work"] == pytest.approx(float(w), abs=1e-11)
        assert row["odd"] == pytest.approx(1.0)
        assert phased["work"] == pytest.approx(direct(n, 1 / 108), abs=1e-11)


def test_receipt():
    check(run(), json.loads(OUT.read_text()))
