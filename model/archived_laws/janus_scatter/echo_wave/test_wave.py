"""Cross-check pole weights, endpoint addressing, score denominators and clocks."""
from collections import Counter
from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from ...janus import law, network
from ...janus.fields.transit.erasure import contacts
from . import analysis, detector
from .law import A, B, settle, steer
from .panel import received


def question(p, q, pole):
    x, y = law.reports(p, q, pole)
    return law.Page(x, q, y, x*y)


def test_native_gate():
    # Keep coefficients of 1, sqrt(5) over 40^2. No fitted ticket widths.
    assert network.side(A, B) == 1 and not law.aligned(A, B)
    for signs in product((-1, 1), repeat=3):
        for k in range(3):
            s = signs[k]
            for literal in (True, False):
                count = Counter()
                for u, v in product(network.ports, repeat=2):
                    a, b = law.weight(B, u)
                    c, d = law.weight(A, v)
                    first = question(network.pole(A, s), B, u)
                    second = question(network.pole(B, first.w), A, v)
                    g = steer(signs, [first]*3, [second]*3, k, True, literal)
                    # A sign inversion changes the product, a rotation does not.
                    key = 0 if np.prod(g) != np.prod(signs) else first.y
                    expected = tuple(-x for x in signs) if not key else (
                        signs[-key], signs[1-key], signs[(2-key) % 3])
                    assert g == expected
                    count[key, 0] += a*c+5*b*d
                    count[key, 1] += a*d+b*c
                assert (count[0, 0], count[0, 1]) == ((400, -80*s) if literal else (320, 0))
                for turn in (-1, 1):
                    assert (count[turn, 0], count[turn, 1]) == (
                        (600, 40*s) if literal else (640, 0))


def test_prediction_without_scores():
    for n in (20, 80):
        a = analysis.forecasts(n, True)
        np.testing.assert_allclose(a[:5], analysis.D*analysis.G**np.arange(5), atol=1e-14)
        control = analysis.forecasts(n, False)
        assert control[1] == pytest.approx(7*analysis.D/15)
        assert control[-1] == pytest.approx(-a[-1])


@pytest.mark.parametrize("literal", (True, False))
def test_detector_from_copies(literal):
    near = contacts(20)
    edge = detector.opposite(near)
    books = settle(0, 53794010, literal=literal)
    raw = np.frombuffer(received(books, near), dtype="u1").reshape(1, 60, 48)
    pages = detector.unpack(raw, edge)
    # Independent reading of the authors, before the packet permutation.
    for i, history in enumerate(books):
        for t, entry in enumerate(history[:-1]):
            for k, page in enumerate(entry.reply[1:]):
                slot = edge[3*i+k%3]
                at = 0 if t == 0 else 1+3*(t-1)+k//3
                assert detector.verdict(pages[0, slot, at]) == page.w
                assert detector.second(pages[0, slot, at]) == page.y
    assert books == settle(0, 53794010, order=1, literal=literal)
    assert books == settle(0, 53794010, order=2, literal=literal)
    damaged = raw.copy()
    damaged[0, 0, 0] ^= 3
    with pytest.raises(ValueError, match="Conflicting"):
        detector.unpack(damaged, edge)
    detector.clocks(pages, edge, True, literal)
    with pytest.raises(ValueError, match="local choice"):
        detector.clocks(pages, edge, True, not literal)


def test_mark_keeps_misses():
    first = np.array([[0, 0, 0, 0], [1, 0, 1, 0], [0, 0, 0, 1]])
    hist, values = detector.stopping(np.full((3, 5), 7), (first, first))
    assert hist[0].tolist() == [1, 0, 0, 1, 1]
    assert values[:, 0].tolist() == [0, 27*7, 7]


def test_fixed_receipts():
    from .timing import limits
    records = list(map(json.loads, Path(__file__).with_name("receipts.jsonl").read_text().splitlines()))
    assert [(a["n"], a["literal"]) for a in records] == [
        (20, True), (80, True), (20, False), (80, False)]
    for row in records:
        n, size = row["n"], row["count"]
        entries = n*size*(5 if n == 20 else 11)
        assert size == (2048 if n == 20 else 1024)
        assert row["different_routes"] > 0 if row["literal"] else row["different_routes"] == 0
        assert [a["reverse"] for a in row["arms"]] == [True, False]
        for arm in row["arms"]:
            assert sum(arm["steering"][2:]) == entries
            assert all(sum(x) == entries for x in arm["pairs"])
            assert all(sum(x) == size for x in arm["marks"])
            means, widths = analysis.readings(row, arm)
            forecast = analysis.forecasts(n, arm["reverse"])+analysis.extra(row, arm)
            assert all(abs(x-y) <= w for x, y, w in zip(means, forecast, widths, strict=True))
            rival = analysis.forecasts(n, not arm["reverse"])
            ties = [k for k in range(7) if abs(means[k]-rival[k]) <= widths[k]]
            assert ties == ([0, 4] if row["literal"] and n == 80 and arm["reverse"] else [0])
            assert (abs(means[7]) > widths[7]) == (row["literal"] and arm["reverse"])
            if arm["reverse"] and not row["literal"]:
                assert means[8]-widths[8] > -analysis.D**3/5
        if not row["literal"]:
            assert all(a < b for a, b in zip(limits(row), (.10, .14, .24, .35, .69), strict=True))


def test_short_walk_traces():
    for n in (20, 80):
        edge = detector.opposite(contacts(n))
        matrix = np.eye(3*n, dtype=np.int64)
        for expected in (0, 1, 0, 17):
            matrix = detector.propagate(matrix, edge)
            assert matrix.trace() == expected*3*n
