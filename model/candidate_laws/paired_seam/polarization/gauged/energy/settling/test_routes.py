"""Check path predictions with endpoint blindness and with electric words restored."""

from dataclasses import replace

import numpy as np
import pytest

from ...law import charges, prices
from ...timing.reader import overlap
from ..law import Repair
from ..order import WEAK
from .contact import polar
from .neutral import batches
from .occupation import CHARGE, MOVES
from .route_reader import External, predict
from .routes import TICKS, compare, cost, endpoint, geometry
from .source import controls
from .test_occupation import projected_cost
from .words import STRENGTH, carrier


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_two_paths_and_changed_law(level):
    net = carrier(level)
    for rule, r in ((Repair(), 3), (WEAK, 2), (Repair(branch="global"), 3)):
        final = (polar(1, r),)*len(net.neighbours)
        out = compare(net, final, rule)
        for j, (row, p) in enumerate(zip(out["examples"], charges(rule.branch), strict=True)):
            x = row["external"]
            assert x["start"]["mode"] == 2*j and x["start"]["change"] == -1
            assert x["end"]["mode"] == 2*j+1 and x["end"]["change"] == 1
            assert x["price"].low <= prices()[p]*.011 <= x["price"].high
            assert x["long"].high-x["long"].low < .00002
            assert row["subtracted"].high-row["subtracted"].low < 1e-6
            if p:
                assert x["long"].low > x["short"].high
                with pytest.raises(ValueError):
                    overlap(x["material"], x["short"].scale(2)-x["long"])
            else:
                assert row["short"] == row["long"]
                assert x["material"].low <= row["short"] <= x["material"].high
        charged, neutral = out["examples"][3:]
        assert charged["subtracted"].low <= neutral["short"] <= charged["subtracted"].high


def test_separate_projections_on_both_paths_and_reversed_roles():
    net = carrier(1)
    n = len(net.neighbours)
    rule = Repair()
    final = (polar(1, 3),)*n
    paths, stars = geometry(net)
    a, b = stars[0][0], stars[1][0]
    price = prices()[3]
    projected = projected_cost(net, rule)
    original = np.zeros((n, 10, 2))
    original[:, :, 0] = 1
    initial = projected(original)
    # Opposite launch spin and direction to the report.
    pair = original.copy()
    pair[b, 7, 0] = 0
    pair[a, 6, 1] = 1
    left, right = [External(controls(net, final, rule, times, star=star))
                   for star, times in zip(stars, TICKS, strict=True)]
    local = endpoint(net, final, rule, stars[0], TICKS[0], 6, 1, price)
    far = endpoint(net, final, rule, stars[1], TICKS[1], 7, -1, price)
    report = predict(left, right, local, far)
    assert report["start"]["change"] == 1 and report["end"]["change"] == -1
    for path, key in zip(paths, ("short", "long"), strict=True):
        field = np.zeros(n)
        for x, y in zip(path[:-1], path[1:], strict=True):
            field[[x, y]] += price/2
        shared = field+field[net.neighbours].mean(axis=1)

        def full(word):
            trace = 3*(word[:, :, 1]-word[:, :, 0]) @ STRENGTH
            return projected(word)+field.sum()-rule.coupling*trace @ shared

        actual = .011*(full(pair)-initial)
        assert abs(actual-cost(net, final, rule, path[::-1], 7, 6, price)) < 1e-11
        assert report[key].low <= actual <= report[key].high
        for move, reading in zip(MOVES, local.moved, strict=True):
            trial = pair.copy()
            trial[0, :, 0] += np.minimum(move, 0)
            trial[0, :, 1] += np.maximum(move, 0)
            assert abs(.011*(full(trial)-full(pair))-reading) < 1e-11
    with pytest.raises(ValueError):
        predict(left, right, local, replace(far, moved=far.moved+.001))
    with pytest.raises(ValueError):
        predict(left, right, local, endpoint(net, final, rule, stars[1], TICKS[1], 7, 1, price))
    with pytest.raises(ValueError):
        predict(left, right, local, endpoint(net, final, rule, stars[1], TICKS[1], 7, -1, 0.))


def test_undetermined_split_under_a_conserved_charge_term():
    nu = 2.
    # Added local energy nu*Q cancels even with counter changes. All
    # coherent parity rotations preserve the number in each slot.
    assert CHARGE.sum() == 0
    assert not (MOVES @ (nu*CHARGE)).any()
    for lost, added in batches("electric"):
        assert not ((added-lost) @ (nu*CHARGE)).any()
    net = carrier(1)
    final = (polar(1, 3),)*len(net.neighbours)
    report = compare(net, final, Repair())
    for p, row in zip(charges("electric"), report["examples"], strict=True):
        x = row["external"]
        a = x["start"]["cost"]
        b = x["end"]["cost"]
        shifted_a = a.low-nu*p*TICKS[0][0]
        shifted_b = b.low+nu*p*TICKS[1][0]
        if p:
            assert not a.low <= shifted_a <= a.high
            assert not b.low <= shifted_b <= b.high
        scale = TICKS[0][0]/TICKS[1][0]
        assert shifted_a+scale*shifted_b == pytest.approx(a.low+scale*b.low)
