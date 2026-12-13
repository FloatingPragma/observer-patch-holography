"""Use all signed native links to check the reduced searches and both attaining words."""

from fractions import Fraction as F
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS,
    ElectricField,
    swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.short import (
    search as s,
)


def replay(word):
    face = list(range(6))
    # Separate the three positive colours, even though the search groups them.
    stocks = [5, 1, 4, 4, 4, 2, 3, 4, 4, 4, 4, 4]
    initial = stocks.copy()
    following = list(s.TOKENS)
    start = {(x, y): int(y == 0) - int(x == 0) for x, y in s.EDGES}
    field = ElectricField(s.EDGES, start, faces=[face])
    peak = F(1, 12)
    winding = 0
    shifts = [0]
    b = F(0)
    signed = [0] * 12
    for op in word:
        if op == ".":
            prior = field.read(0, 1)
            field.step()
            b = 3 * (field.read(0, 1) - prior)
            shifts.append(0)
        else:
            j = ord(op) - ord("a")
            x, y = s.EDGES[j]
            t = swap_term(stocks[x], stocks[y], field.read(x, y))
            if j < 6:
                shifts[-1] += t.flux - t.prior_flux
                winding += int(stocks[x] == 5) - int(stocks[y] == 5)
            signed[j] += t.flux - t.prior_flux
            field.apply_term(x, y, t)
            following[x], following[y] = following[y], following[x]
            stocks[x], stocks[y] = t.left, t.right
        assert field.divergence() == {i: CHARGE_THIRDS[k] for i, k in enumerate(stocks)}
        e = [field.read(*p) for p in s.EDGES]
        total = sum(e[:6])
        price = (sum(x * x for x in e) + b * b - b * total / 3) / 36
        assert 216 * price == s.work(tuple(following), total, b)
        peak = max(peak, price)
    assert stocks == initial and winding == 6
    assert signed == [3] * 6 + [0] * 6
    assert b == 0 and all(field.read(*p) == v for p, v in start.items())
    return shifts, peak, tuple(following)


def test_booking():
    data = json.loads((Path(s.__file__).parents[1] / "readings.json").read_bytes())
    assert (
        data["manifest_sha256"]
        == "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
    )
    assert data["sites"][0] == 1553777120
    reading = data["measurements"]["returned"]
    assert reading["program"] == [-1 if c == "." else ord(c) - 97 for c in s.SHORT]
    assert F(reading["peak"]) == F(2, 3)
    assert (reading["transported_thirds"], reading["lower_laps"]) == (-3, 1)


def test_lengths():
    sizes, counts, peak = s.meet(s.START)
    assert sizes == [[i, i] for i in (1, 7, 27, 107, 420, 1675)]
    assert counts == [0] * 9 + [8] and peak == 144
    _, tagged, _ = s.meet(s.TOKENS)
    assert tagged == [0] * 10
    assert s.below_threshold() == 1482


def test_words():
    for word, want, cost, extra in (
        (s.SHORT, [6, 4, -1, 0, 9], F(2, 3), "dc"),
        (s.LOW, [3, -1, 2, -1, 6, -1, 2, -1, 6, -1, 2, -1, 3], F(7, 36), "dkic"),
    ):
        shifts, peak, tokens = replay(word)
        assert shifts == want and peak == cost and tokens != s.TOKENS
        assert replay(word + extra) == (shifts, peak, s.TOKENS)


def test_reverse_wait():
    for u in range(-12, 13):
        for v in range(-12, 13):
            for reverse in (True, False):
                seq = list(s.waits(u, v, reverse))
                assert seq[0] == (u, v)
                for x, y in seq:
                    assert (x - y) ** 2 + 5 * y * y == (u - v) ** 2 + 5 * v * v
                for a, b in zip(seq, seq[1:]):
                    assert s.wait(*b, not reverse) == a
