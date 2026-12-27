"""Cross-check every moved question and the reserved comparison at both sizes."""

from fractions import Fraction
import json
from pathlib import Path

from flint import arb, ctx
import pytest

from ..janus import network
from . import menu, odds, odds_prediction as prediction, odds_replay, odds_trial as trial
from .exact import ROOT


def receipt(name):
    return json.loads(Path(__file__).with_name(f"odds_{name}.json").read_text(encoding="utf-8"))


def close(x, y):
    assert (x-y).contains(0) and abs(x-y) < 1e-40


@pytest.mark.parametrize("code", [0, 7, 4])
def test_sign_instrument(code):
    s = (1+ROOT/5)/2
    r2 = sum(v*v for v in odds.preparation(code))/2
    assert r2 == (s if not code else (15+(2 if code == 7 else -2)*ROOT)/25)
    if code:
        # Distinct square classes certify independent log gaps.
        def norm(a):
            return a.a*a.a-5*a.b*a.b

        assert norm(s) == Fraction(1, 5)
        assert norm(r2) == Fraction(41, 125)
        assert norm(s/r2) == Fraction(25, 41)

    with ctx.workprec(256):
        hand = {0: "A", 7: "plus", 4: "minus"}[code]
        alpha = 2*odds.real(s).sqrt().atanh()
        for step in range(-3, 4):
            cuts = odds.projections(code, step)
            direct = odds_replay.rotated(code, step)
            for x, y in zip(cuts, direct, strict=True):
                close(x, y)
            close(sum(v*v for v in cuts), arb(2))
            close(sum(x*odds.real(y) for x, y in zip(cuts, odds.preparation(code)))/2,
                  odds.real(odds.preparation(code)[3 if code else 0]))
            close(cuts[3 if code else 0], prediction.score(odds.real(ROOT/5), alpha, hand, abs(step)))
            if step == 0:
                continue
            axis, sides = odds_replay.distribution(code, step)
            boundaries = [arb(0)] + axis + [arb(1)]
            for p in network.ports:
                mean = arb(0)
                for k, u in enumerate(menu.AXES):
                    chance = sides[int(network.side(p, u) < 0)][k]
                    mass = boundaries[k+1]-boundaries[k]
                    assert mass > 0
                    mean += mass*(2*chance-1)
                k = menu.AXES.index(min(p, network.opp[p]))
                close(mean, cuts[k] if p in menu.AXES else -cuts[k])


def test_boundary():
    low, high = odds.thresholds(0, 1, 64)[0][0]
    assert high == low+1
    with pytest.raises(ValueError, match="longer ticket"):
        odds.select(0, 1, iter([low]))
    assert odds.select(0, 1, iter([low, 0])) == 0
    assert odds.select(0, 1, iter([low, 2**64-1])) == 1
    with pytest.raises(ValueError, match="64-bit"):
        odds.select(0, 1, iter([-1]))


def test_pilot():
    pilot = receipt("pilot")
    assert trial.collect(1, True) == pilot
    assert sum(pilot["initial"]["contrast"]) == 2*80*192
    assert prediction.band(pilot["initial"]["contrast"]).contains(odds.real(ROOT/5))
    assert prediction.band(pilot["initial"]["angle"]).contains(
        (2*odds.real((1+ROOT/5)/2).sqrt().atanh()).cos()
    )
    with pytest.raises(ValueError, match="Calibration"):
        trial.collect(0, True)


@pytest.mark.parametrize("level", [0, 1])
def test_held(level):
    pilot = receipt("pilot")
    data = receipt("held")
    assert len(data) == 2 and trial.collect(level, False) == data[level]
    row = data[level]
    n = row["size"]*row["homes"]
    assert row["size"] == (256 if level else 80)
    g = odds.real(ROOT/5)
    s = (1+g)/2
    initial = row["initial"]
    assert sum(initial["contrast"]) == 2*n
    assert sum(initial["a"]) == sum(initial["plus"]+initial["minus"]) == n
    for name, value in (("contrast", g), ("a", s),
                        ("plus", s+(1-s)*g), ("minus", s-(1-s)*g)):
        assert prediction.band(initial[name]).contains(value)
    if not level:
        assert "final" not in row
        return
    log = prediction.ranges(pilot)
    linear = prediction.ranges(pilot, linear=True)
    alpha = 2*s.sqrt().atanh()
    final = row["final"]
    for hand, values in final.items():
        assert len(values) == 4 and values[0][0] == 0
        for k, counts in enumerate(values):
            seen = prediction.band(counts)
            expected = prediction.score(g, alpha, hand, k)
            assert seen.contains(expected)
            assert seen.overlaps(log[hand][k])
    assert sum(map(sum, final["A"])) == n
    for a, b, c in zip(final["A"], final["plus"], final["minus"], strict=True):
        assert sum(a) == sum(b+c)
    assert prediction.band(final["A"][0]) > prediction.band(final["A"][1])
    target = prediction.band(final["minus"][3])
    assert log["minus"][3] < linear["minus"][3]
    assert target.overlaps(log["minus"][3]) and target < linear["minus"][3]
