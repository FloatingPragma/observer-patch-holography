"""Independent transfer polynomial, local energy balance and dark controls."""

from collections import Counter
from fractions import Fraction as F
import json

from . import read as r


def test_local_transpositions_and_rank():
    p, before, taps = r.pair.prepare()
    r.verify_chart(p, taps)
    # Independent cycle dimension via connectivity of the 12 owners.
    edges = [(p["taps"][i][0], p["taps"][i][3]) for i in taps]
    owners = {x for edge in edges for x in edge}
    seen = {min(owners)}
    while True:
        new = seen.union(*(set(edge) for edge in edges if seen.intersection(edge)))
        if new == seen:
            break
        seen = new
    assert owners == seen
    assert len(edges) - len(seen) + 1 == 2
    for j, word in enumerate((r.FIRST, r.SECOND)):
        assert len(word) == 10
        labels = before.copy()
        e = [F(0)] * len(p["taps"])
        r.exchange(p, word, labels, e)
        assert labels == before
        assert all(z == int(i // 6 == j) for i, z in enumerate(e))
        assert r.outward(p, e) == {}
    q = json.loads((r.HERE / "record.json").read_bytes())
    assert q == r.record()
    closed = q["closed"]
    assert closed["first"]["next"] == closed["second"]["next"] == ["-14/171", "5/171"]
    assert closed["sum"]["next"] == ["-28/171", "10/171"]
    assert closed["difference"]["next"] == ["0", "0"]
    assert closed["difference"]["inside_4_6"] == ["1", "-1"]
    assert q["squared_area_rim"]["magnetic_2_3"] == ["5/1083", "1/3"]


def test_two_step_polynomial_and_finite_resolution():
    p, before, _ = r.pair.prepare()
    q = r.record()
    resp = q["reversed_after_one"]
    assert q["det_at_release"] == "-4/513"
    assert q["det_next"] == "-6400/789507"
    # For restored stocks, applying -e after one free wait leaves (2K+K²)e
    # at the next comparison, K = -h² C A^-1 Cᵀ. Only faces 0..3 feed K e.
    sides = list(zip(p["left"], p["right"], strict=True))

    def k(i, j):
        return sum(
            -F(2, 3 * p["corners"][f])
            * (1 if sides[i].index(f) == sides[j].index(f) else -1)
            for f in set(sides[i]).intersection(sides[j])
            if f >= 0
        )

    for name, source, z in (("six", 6, -4), ("seven", 7, -3)):
        x = resp[name]
        assert x["labels_restored"] and not x["released_thirds"]
        assert x["pending_thirds"]
        assert [F(v) for v in x["prior_and_release"]] == [
            z * k(i, source) for i in r.LISTEN
        ]
        for i, value in zip(r.LISTEN, x["next"], strict=True):
            kk = sum(k(i, j) * k(j, source) for j in range(len(sides)))
            assert F(value) == z * (2 * k(i, source) + kk)
    assert q["controls"]["unreturned"]["next"] != resp["both"]["next"]
    assert q["controls"]["delayed"]["next"] == resp["both"]["prior_and_release"]
    assert q["controls"]["immediate_undo"]["next"] == ["0", "0"]
    assert q["controls"]["masked"]["next"] == resp["seven"]["next"]
    for key in ("prior_and_release", "next"):
        (a, b), (c, d) = [[F(t) for t in resp[k][key]] for k in ("six", "seven")]
        eps = F(1, 342)
        assert eps * sum(map(abs, (a, b, c, d))) + 2 * eps**2 < abs(a * d - b * c)
    # A first difference of exactly 1/171 is feasible on tap 3.
    assert r.pilot(p, before, (3,), (3,))["prior_and_release"] == ["1/171", "1/171"]


def test_signed_transfers_and_face_balance():
    p, before, _ = r.pair.prepare()
    z = r.first_flux(p, before, r.FIRST)
    assert z["magnetic_2_3"] == ["5/57", "1/3"]
    a, b = map(F, z["signed_transfer_23_37"])
    assert a / b == F(-336, 25)
    sides = list(zip(p["left"], p["right"], strict=True))
    for word in (r.FIRST, r.SECOND, r.FIRST + r.SECOND[::-1], (6, 7)):
        e = [F(0)] * len(sides)
        r.exchange(p, word, before.copy(), e)
        u, f = r.pair.echo.step(p, e, [F(0)] * len(p["ids"]))
        _, ff = r.pair.echo.step(p, u, f)
        b = [6 * x / area for x, area in zip(f, p["corners"], strict=True)]
        through = Counter()
        balances = Counter()
        transfers = r.first_flux(p, before, word)["signed_transfer_23_37"]
        for i, (left, right) in enumerate(sides):
            if right < 0:
                assert u[i] == e[i] == 0
                continue
            flow = (
                (b[left] ** 2 - b[right] ** 2) / 36
                if not e[i]
                else ((e[i] + u[i]) * (b[left] + b[right]) / 12)
            )
            if i in r.LISTEN:
                assert F(transfers[r.LISTEN.index(i)]) == flow
            through[left] += flow
            through[right] -= flow
            balances[left] += (u[i] ** 2 - e[i] ** 2) / 4
            balances[right] += (u[i] ** 2 - e[i] ** 2) / 4
        for i, field in enumerate(b):
            assert balances[i] + field * ff[i] / 2 + through[i] == 0


def test_prior_dark_writes_and_later_motion():
    p, labels, inner = r.pair.prepare()
    idle = [F(0)] * len(p["taps"])
    e = idle.copy()
    f = [F(0)] * len(p["ids"])
    mutable = labels.copy()
    for note in ((4, 6), (), (6, 4), r.FIRST + r.SECOND[::-1], ()):
        r.exchange(p, note, mutable, e)
        e, f = r.pair.echo.step(p, e, f)
        assert all(x == 0 for i, x in enumerate(e) if i not in inner)
    assert mutable == labels
    assert not r.outward(p, e)
    assert any(e) and any(f)
    for _ in range(12):
        e, f = r.pair.echo.step(p, e, f)
        assert f[0] + f[1] == 0 and all(x == 0 for x in f[2:])
        assert all(x == 0 for i, x in enumerate(e) if i not in inner)
