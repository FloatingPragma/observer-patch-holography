"""Reproduce the two scoped product and transfer readings from local inputs."""

from fractions import Fraction
import json
from math import hypot, pi, sin, sqrt

import numpy as np

from .. import runner
from ..dynamics import CHARGE_THIRDS, Sector
from .row_26 import silent_stars as stars


def test_ow01_bidirectional_unit_and_hypothetical_half():
    ids, rail = stars.rt.inputs()
    home = dict(zip(stars.NAMES, ids, strict=True))
    panel = rail["panels"]["P"]
    assert panel["tap"] == [1597177765, 1597177786]
    links, path, channels = stars.channels()
    p2 = path @ channels[:, 2]
    assert p2.tolist() == json.loads(stars.OUT.read_text())["P2"]
    assert p2.tolist() == [
        round(162 * r[1] / rail["denominator"]) for r in panel["held"]
    ]
    ab, dl = map(links.index, ("AB", "DL"))
    assert channels[ab, 2] == 39 and channels[dl, 2] == 2
    for lower, first, parked, hit in (("A", -1, -38, 79), ("B", 2, 79, -38)):
        stocks = {h: 1 if h in "GJK" else 0 for h in stars.NAMES}
        stocks[lower] = 5
        q = np.array([CHARGE_THIRDS[v] for v in stocks.values()])
        assert q.sum() == 0 and q @ p2 == parked
        flux = q @ path
        assert (flux[ab], flux[dl]) == (first, 0)
        assert stocks["D"] == stocks["L"] == 0
        a, b = home["A"], home["B"]
        sector = Sector([(a, b)], {a: stocks["A"], b: stocks["B"]}, [first])
        display = {}
        for prob, (field,) in zip(
            abs(sector.evolve(2)) ** 2, sector.fluxes, strict=True
        ):
            # Sharp terminal copies. Only AB changes before the two field writes.
            after = flux.copy()
            after[ab] = field
            display[int(after @ channels[:, 2])] = prob
        assert set(display) == {parked, hit}
        assert abs(display[hit] - 0.99968732) < 5e-9
        # Fractional current is a linear receiver control outside the stock alphabet.
        half = parked + int(channels[ab, 2]) * Fraction(3 if lower == "A" else -3, 2)
        assert half == Fraction(41, 2) == Fraction(hit + parked, 2)
        assert all(abs(half - x) > 1 for x in display)


def test_ow09_strict_origin_and_direct_controls():
    saved = json.loads(runner.FILE.read_text())
    chart = runner.check_chart()
    assert chart == saved["source"] and chart["home_loads_12_16_0"] == [2, 1, 0]
    edges = [tuple(r["edge"]) for r in chart["contacts"]]
    assert edges == [(16, 12), (0, 16)]
    # The proposed fresh preparation instead puts a vacancy at 16.
    birth = saved["birth"]
    runner.check(runner.strict_source(edges), birth)
    terms = runner.repair_terms(0, 6, 3)
    for coin in (0, 1):
        assert {
            (t.left, t.right, t.flux, float(t.amplitude))
            for t in terms
            if t.collar[0] == coin
        } == {(4, 5, 3, 0.5), (5, 4, 0, -0.5)}
    # Quiet primary service retains the vacant receiver on either released word.
    for t in terms:
        (quiet,) = runner.repair_terms(0, t.left, 3)
        assert (quiet.left, quiet.right, quiet.flux) == (0, t.left, 3)

    sector = Sector(edges, {0: 0, 16: 4, 12: 5}, [3, 3])
    assert sector.owners == (0, 12, 16)
    target = sector.words.index((4, 5, 0))
    assert [
        (r["owner"], r["stock"], r["charge"]) for r in birth["outcomes"][target]
    ] == [(0, 4, 0), (12, 5, -3), (16, 0, 0)]
    a, b = [sector.words.index(w) for w in ((0, 5, 4), (0, 4, 5))]
    assert (sector.fluxes[a], sector.fluxes[b]) == ((3, 3), (0, 3))
    direct = np.eye(len(sector.words))[[a, b]]
    coherent = (direct[0] - direct[1]) / sqrt(2)
    for bank in birth["banks"]:
        # A preassembled coherent pair imitates every follow-up, including late stops.
        actual = abs(sector.evolve(bank["count"], coherent)) ** 2
        np.testing.assert_allclose(actual, bank["probabilities"], atol=1e-12, rtol=0)
    before, stop = birth["banks"][1:3]
    assert before["count"] == 1 and before["probabilities"][target] == 0
    assert stop["count"] == 2
    rate = stop["probabilities"][target]
    assert abs(rate - 0.26325490) < 5e-9
    assert abs(stop["lower_at_0"] - 0.23660214) < 5e-9
    g = pi / 4
    w = hypot(g, 1 / 24)
    h = (g * sin(w) / w) ** 2
    # Interference on 16–12 followed by a half-probability neutral hop to 0.
    assert abs(rate - (1 / 4 + h / (48 * g))) < 1e-12
    assert abs(stop["lower_at_0"] - (1 - 2 * rate) * h) < 1e-12
    sharp = [abs(sector.evolve(2, v)[target]) ** 2 for v in direct]
    np.testing.assert_allclose(sharp, [(1 - h) / 2, h / 2], atol=1e-12, rtol=0)
    assert max(sharp) < 0.250151 and rate - max(sharp) > 2 * 0.0065
    assert abs(stop["marked"][target] - sum(sharp) / 2) < 1e-12

    # Replace the upper alone with an empty site, preserving fields and coherence.
    blank = Sector(edges, {0: 0, 16: 0, 12: 5}, [3, 3])
    assert blank.exterior == sector.exterior
    assert all(4 not in word for word in blank.words)
    v = np.zeros(len(blank.words))
    v[blank.words.index((0, 5, 0))] = 1 / sqrt(2)
    v[blank.words.index((0, 0, 5))] = -1 / sqrt(2)
    lower = sum(p for word, p in blank.distribution(2, v).items() if word[0] == 5)
    assert abs(lower - stop["lower_at_0"]) < 1e-12
