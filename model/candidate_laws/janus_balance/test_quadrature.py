"""Audit the two final settings against independent axes and the registered bounds."""

import json
from pathlib import Path

from flint import arb, ctx
import pytest

from ..janus import network
from . import menu, odds, odds_replay, quadrature as q


def receipt(name="quadrature"):
    return json.loads(Path(__file__).with_name(f"{name}.json").read_text(encoding="utf-8"))


def close(x, y):
    assert (x-y).contains(0) and abs(x-y) < 1e-40


@pytest.mark.parametrize("code", [0, 7, 4])
def test_second_direction(code):
    with ctx.workprec(256):
        name = "minus" if code == 4 else "plus"
        gap, z = q.channel(name, int(code != 0))
        slot = menu.AXES.index(5 if code else 0)
        for k in range(-3, 4):
            cuts = odds.projections(code, k, True)
            direct = odds_replay.rotated(code, k, True)
            for x, y in zip(cuts, direct, strict=True):
                close(x, y)
            close(sum(v*v for v in cuts), arb(2))
            close(sum(x*odds.real(y) for x, y in zip(cuts, odds.preparation(code))), arb(0))
            close(cuts[slot], (1-z).sqrt()*(gap*k).sin())
            close(cuts[slot], -odds.projections(code, -k, True)[slot])
            close(odds.projections(code, k)[slot], odds.projections(code, -k)[slot])

            axis, sides = odds_replay.distribution(code, k, True)
            boundaries = [arb(0)] + axis + [arb(1)]
            for p in network.ports:
                mean = arb(0)
                for j, u in enumerate(menu.AXES):
                    chance = sides[int(network.side(p, u) < 0)][j]
                    mass = boundaries[j+1]-boundaries[j]
                    assert mass > 0
                    mean += mass*(2*chance-1)
                i = menu.AXES.index(min(p, network.opp[p]))
                close(mean, cuts[i] if p in menu.AXES else -cuts[i])


@pytest.mark.parametrize("arm", [0, 1, 2])
def test_replay(arm):
    row = receipt()[arm]
    assert q.collect(arm) == row
    assert row["size"] == (128 if arm == 2 else 256)
    with ctx.workprec(192):
        for side in (0, 1):
            total = 0
            for name in ("plus", "minus"):
                gap, z = q.channel(name, side)
                cells = row["groups"][name][side]
                assert len(cells) == 4
                for count, cell in enumerate(cells):
                    total += sum(cell)
                    sine, cosine = (count*gap).sin_cos()
                    expected = z+(1-z)*cosine if not arm else (1-z).sqrt()*sine
                    if arm == 2 and side:
                        expected = -expected
                    assert q.band(cell).contains(expected)
                    assert q.likelihood(cell).contains(expected)
            assert total == 80*row["size"]


def test_controls():
    with pytest.raises(ValueError, match="No advances"):
        odds.settle(0, 0, 0, transverse=True)
    data = receipt()
    assert len(data) == 3
    old = receipt("odds_held")[1]
    direct = data[0]["groups"]
    assert data[0]["sha256"] == old["sha256"]
    for name in ("plus", "minus"):
        assert direct[name][1] == old["final"][name]
        a, b = [row["groups"][name] for row in data[1:]]
        assert q.band(a[0][1]) > 0 and q.band(a[0][1]).overlaps(q.band(b[0][1]))
        assert q.band(a[1][1]) > 0 and q.band(b[1][1]) < 0
    for i, original in enumerate(old["final"]["A"]):
        assert [sum(direct[name][0][i][j] for name in direct) for j in (0, 1)] == original

    bounds = q.limits(data)
    for count in (1, 2):
        assert bounds["minus", count][1] < arb(1)/2
    for count in (0, 3):
        assert bounds["plus", count][1] > 1
    refined = q.limits(data, sharper=True)
    for name, row in (("plus", (387, 164, 103, 431)), ("minus", (34, 111, 210, 174))):
        for n, cap in enumerate(row):
            floor, risk = refined[name, n]
            assert (cap-1) < 1000*risk < cap
            assert floor > (1.35 if name == "plus" and n in (0, 3) else .94)


def test_tail_endpoints():
    with ctx.workprec(192):
        for m, p in ((0, 375), (375, 0), (13, 61), (80, 80)):
            interval = q.likelihood([m, p])
            assert interval.contains(arb(p-m)/(p+m))
            for edge in (interval.lower(), interval.upper()):
                x = (1+edge)/2
                if 0 < x < 1:
                    # Check the tail via the likelihood ratio, without logarithms.
                    assert (x*(m+p)/p if p else 1)**p * (
                        (1-x)*(m+p)/m if m else 1)**m < arb(1)/1920
                else:
                    assert (not m and x >= 1) or (not p and x <= 0)


def test_endpoint_certificate(monkeypatch):
    # Exercise both orientations and the phase subtraction on known point masses.
    monkeypatch.setattr(q, "likelihood", lambda value: value)
    with ctx.workprec(192):
        a, b = [q.channel("plus", i)[0] for i in (0, 1)]
        for n in (0, 3):
            lower = q.floor("plus", n, True)
            for x in (arb(0), arb(1)/100, arb(1)/2, arb(237)/100, arb(3)):
                time = n+x if n == 0 else n-x
                rows = [{"groups": {"plus": [{}, {}]}} for _ in range(2)]
                for side in (0, 1):
                    gap, z = q.channel("plus", side)
                    rows[0]["groups"]["plus"][side][n] = z+(1-z)*(gap*time).cos()
                    rows[1]["groups"]["plus"][side][n] = (1-z).sqrt()*(gap*time).sin()
                score = q.defect(rows, "plus", n, True)
                expected = 2-(x*a).cos()-(x*b).cos()+2*((x*b).sin()-b/a*(x*a).sin())
                assert abs(score-expected) < 1e-40
                assert score >= (lower if x >= arb(1)/2 else 0)
