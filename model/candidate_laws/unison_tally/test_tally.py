"""Exact detector controls and full Python settlements on small spheres."""

from collections import Counter
from fractions import Fraction as F

import pytest

from ..unison import observer
from ..unison_loom.circuit_work.release import compare
from .audit import read
from .fields import contacts
from .free import track as follow_free
from .impact import blinded, compare_trace, reconstruct, track
from .material import Meter
from .meters import CLOSE, OTHER, OPEN
from .observe import observe
from .release import trial
from .scale import analyze, classical, duration, forecast, weigh


def test_local_impacts_include_refusals_and_preserve_every_comparison():
    # A complete graph of four gives a trivalent fixture with distinct return ports.
    links = [[j for j in range(4) if j != h] for h in range(4)]
    for a in range(1, 17):
        for b in range(1, 17):
            for f in range(1, 8):
                direct = Meter(0, 1, a, b, links, False, 0)
                reverse = Meter(0, 1, a, b, links, True, 0)
                g = direct.fire(f)
                assert g == reverse.fire(f)
                assert direct.words == reverse.words
                if a * b % (a + f):
                    assert not g and direct.words == [a, b]
                    continue
                assert direct.words == [a + f, b - g] and g > 0
                w = f - g
                p = a - b
                q = p + f + g
                e = a + b
                v = F(abs(p), e)
                u = F(abs(q), e + w)
                assert weigh(f, g, v, u) == {(e, p, 4 * a * b)}
                assert classical(f, g, v, u) == (w == 0)
                if w:
                    assert duration([0, w], [abs(p), abs(p), abs(q)]) == (e, e, e + w)
                else:
                    assert duration([0, w], [abs(p), abs(p), abs(q)]) is None


def test_before_capture_meter_and_singular_controls():
    shots = [(1, 2), (2, 1)]
    assert reconstruct(shots) == [(1, 4), (2, 2), (4, 1)]
    assert blinded(shots) == ([16] * 3, [5, 4, 5], [3, 0, 3])
    for hits in [[(0, 0), (2, 1)], [(1, 1), (0, 0)], [(0, 0)] * 2]:
        assert reconstruct(hits) is None and blinded(hits) is None
    with pytest.raises(ArithmeticError):
        reconstruct([(1, 0), (2, 1)])
    forecasts = list(forecast(shots, [F(3, 5), 0, F(3, 5)]))
    assert forecasts == [(0, False, ((1, 4), 16)), (1, False, ((1, 4), 16))]
    assert not weigh(1, 2, F(2, 5), 0)
    assert not weigh(0, 0, 0, 0)


def test_shortcuts_do_not_get_promoted_to_rest():
    periods = [(5, 3, 1), (4, 0, 2), (5, 0, 4)]
    shots = [(1, 2), (2, 1)]
    trace = compare_trace((0, 0), periods, shots, (4, 1), Counter())
    assert not trace["clock"]
    stats, problems = analyze(trace)
    assert "speed1" in problems and not stats["stationary_and_moving"]
    with pytest.raises(ArithmeticError):
        compare_trace((0, 0), periods, shots, (3, 1), Counter())
    with pytest.raises(ArithmeticError):
        compare_trace((0, 0), [(6, 3, 1)] + periods[1:], shots, (4, 1), Counter())


def test_ambiguous_intersections_are_not_continued():
    m = {(0, 0): (1, 0, 0), (1, 1): (2, 0, 0)}
    paths = {(0, 0): {1: 1}, (0, 1): {0: 1}}
    data = (None, None, m, paths, [(0, 0)], 1)
    assert follow_free(data)[0]["crossed"] == 1
    assert follow_free(data, edges=False)[0]["encounter"] == 1
    assert track((*data, {}, {}))[0]["crossed"] == 1
    assert track((*data, {}, {}), edges=False)[0]["cut"] == 1


@pytest.mark.parametrize("side", [None, 0, 1])
def test_full_replay_and_independent_delivery(side):
    primary = trial("spindle", 1, 6092, side)
    audit = trial("spindle", 1, 6092, side, reverse=True)
    compare(primary, audit, hands=True)
    loom = trial("loom", 1, 6092, side)
    compare(primary, loom, hands=False)
    first, table, _, a = observer.delivered(*primary, who=0, corner_bundle=True)
    last, review, _, b = observer.delivered(*primary, who=79, corner_bundle=True)
    assert a["active_sha256"] == b["active_sha256"]
    records = read(first, table, side is not None)
    assert records == read(last, review, side is not None)
    assert records["strict"]["born"] == len(list(contacts(first))) > 0
    assert len(records["examples"]) > 0
    lab = table["lab"].copy()
    lab[:, :, OTHER] = lab[:, :, OPEN]
    with pytest.raises(ArithmeticError, match="watch"):
        observe(first, lab, impact=side is not None)
    lab = table["lab"].copy()
    lab[-1, 0, CLOSE] += 1
    with pytest.raises(ArithmeticError):
        observe(first, lab, impact=side is not None)
