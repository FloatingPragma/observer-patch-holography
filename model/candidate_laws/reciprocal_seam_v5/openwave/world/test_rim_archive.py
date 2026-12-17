"""Replay both charged detectors from the complete sets of preceding offers."""

import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest
from flint import arb, ctx

from . import lens_archive as a
from . import rim


def registration():
    raw = Path(__file__).with_name("rim_archive.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "43e8beb7bd079983e503bfa1ec6d2108599b26a2349ccc3b4b88e90f2c47c685"
    )
    extra = json.loads(raw)
    assert extra["manifest"] == a.stream.PIN and extra["join"] == a.assess.HASH
    rows = a.records()
    rows.update({r[0]: r for r in extra["rows"]})
    view = a.ldc(rows)
    assert len(view["views"]) == 28 and len(view["rows"]) == 39
    for key, load, *_ in view["rows"]:
        assert rim.law.LOADS[rows[key - a.BASE][4]] == load
    return rows


def complete(rows):
    """Guard, boundary and contact 10 through 12, plus both last visits at 9."""
    done = set(a.predecessors(rows, late=True))

    def prior(x, stop):
        for y, t in a.links(rows[x]).items():
            edge = t, min(x, y), max(x, y)
            if 0 < t < stop and edge not in done:
                assert a.links(rows[y])[x] == t
                done.add(edge)
                prior(y, t)

    for x in (1106, 1107, 1118, 1119):
        prior(x, float("inf"))
    return sorted(done)


def test_two_receiver_forecast():
    rows = registration()
    ordered = complete(rows)
    extra = set(ordered) - set(a.predecessors(rows, late=True))
    assert extra == {
        (4, 784, 22096),
        (5, 784, 787),
        (6, 784, 1104),
        (29, 1105, 1107),
        (30, 1104, 1107),
    }
    sites = sorted({h for _, x, y in ordered for h in (x, y)})
    stocks = [rows[h][4] for h in sites]
    edges = [(sites.index(x), sites.index(y)) for _, x, y in ordered]
    guard, send, hold = (
        ordered.index(e) for e in ((7, 790, 1113), (16, 1106, 1107), (19, 1118, 1119))
    )
    assert rows[1104][4] == 5 and rim.register()[2][1104] == 6
    incoming = Counter()
    bins = [Counter() for _ in range(3)]
    for (x, f, tape), amp in rim.law.primary(stocks, edges, [0] * len(edges)).items():
        if f[guard] != 3:
            continue
        assert all(left in (1, 2) and r in (1, 2) for _, _, left, r, _ in tape)
        weight = (1 << len(edges)) >> sum(left != r for _, _, left, r, _ in tape)
        assert abs(abs(amp) ** 2 * (1 << len(edges)) - weight) < 1e-9
        cell = (((2, 1), 0), ((2, 1), 4), ((1, 1), 0)).index((tape[hold][2:4], f[hold]))
        if tape[send][2:4] == (1, 1):
            assert tape[-2][2:4] == (1, 1) and tape[-1][3] == 1
            incoming[cell, tape[-1][2]] += weight
        a1, b1 = edges[send]
        a2, b2 = edges[hold]
        bins[cell][x[a1], x[b1], f[send], x[a2], x[b2], f[hold]] += weight

    assert incoming == {(0, 1): 448, (0, 2): 64, (1, 1): 448, (1, 2): 64}
    panel = json.loads(rim.OUT.read_bytes())["cells"]
    actual = []
    for i, group in enumerate(bins):
        mass = sum(group.values())
        assert mass == panel[i]["mass"]
        plus3 = np.zeros(3)
        plus4 = 0.0
        eligible = ready = 0
        for (s, t, e, u, v, h), wt in group.items():
            eligible += wt * ((s, t, e) == (5, 4, 0))
            ready += wt * ((u, v, h) == (5, 2, 0))
            plus3 += wt * rim.pulse((a.BASE + 1106, a.BASE + 1107), (s, t), e, 3)
            plus4 += wt * rim.pulse((a.BASE + 1118, a.BASE + 1119), (u, v), h, 4)[0]
        assert eligible == (480 if i < 2 else 0)
        assert ready == (512 if i == 2 else 0)
        assert plus3 / mass == pytest.approx(
            np.array(panel[i]["plus_three"]) * 15 / 8, abs=1e-13, rel=0
        )
        assert plus4 / mass == pytest.approx(
            panel[i]["held_plus_four"], abs=1e-13, rel=0
        )
        actual.append({"plus_three": plus3 / mass, "held_plus_four": plus4 / mass})
    with ctx.workprec(128):
        for weights in ([3, 3, 2], [2, 1, 4], [5, 2, 1]):
            rates, held = rim.mix(actual, weights)
            assert abs(rim.forecast_exterior(rates)[3] - held) < 1e-13
            bounds = [arb(r, 1e-7) for r in rates]
            assert abs(rim.forecast_exterior(bounds)[3] - held) < 2.4e-5
            if weights == [3, 3, 2]:
                a_wrong, _, _, wrong = rim.forecast(rates)
                assert abs(a_wrong + 13 / 32) < 1e-13 and wrong < 0
