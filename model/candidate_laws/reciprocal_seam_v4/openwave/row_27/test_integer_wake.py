"""Independent electric-only polynomials and a held binary reading."""

from collections import defaultdict
from fractions import Fraction as F
import json
from math import hypot, pi, sin

import numpy as np

from . import integer_wake as iw


def lap(g, e):
    """C^T A^-1 C/9 in link coordinates."""
    out = defaultdict(F)
    for bd, a in zip(g.boundary, g.area, strict=True):
        v = sum((e[edge] for edge in bd), F()) / (9 * a)
        for edge in bd:
            out[edge] += v
            out[edge[::-1]] -= v
    return out


def test_matchings_and_one_write():
    p, d, labels = iw.setup()
    links = dict(iw.links(p, labels))
    assert {name: j for name, (_, j) in links.items()} == dict(AB=-4, BC=4, BK=4, DL=-4)
    g = p.chart
    assert len(g.area) == 52
    report = iw.survey(p, d, links)
    assert set(report) == {"AB", "BC", "BK", "DL", "AB+DL", "BC+DL", "BK+DL"}
    assert report == json.loads(iw.OUT.read_text())["min_denominator"]
    for name, mins in report.items():
        coeffs = defaultdict(F)
        for key in name.split("+"):
            edge, j = links[key]
            coeffs[edge] = F(-j)
            coeffs[edge[::-1]] = F(j)
        now = lap(g, coeffs)
        old = defaultdict(F)
        for t, expected in enumerate(mins):
            assert min(v.denominator for v in now.values() if v) == expected > 1
            if name == "BK+DL":
                assert sum(bool(v) for v in now.values()) == 2 * [16, 57, 129, 269][t]
            if t + 1 < len(mins):
                delta = lap(g, now)
                old, now = (
                    now,
                    defaultdict(
                        F, {k: 2 * x - old[k] - delta[k] for k, x in now.items()}
                    ),
                )


def test_second_write_and_missing_remote_contact():
    p, dist, labels = iw.setup()
    links = dict(iw.links(p, labels))
    actual = iw.changed(p, dist, labels, links)
    receipt = json.loads(iw.OUT.read_text())["two_writes"]
    assert (
        actual["AB_DL"]
        == receipt["AB_DL"]
        == [["2", "2"], ["-2", "-2"], ["2", "2"], ["4/9", "0"]]
    )
    assert receipt["loops"] == list(map(list, iw.LOOPS))
    dl = links["DL"][0]
    # With empty magnetic input two field writes give (I - 3L + L²)E.
    for name, part in [("AB", F(2, 81)), ("DL", F(160, 81))]:
        e = defaultdict(F)
        edge, j = links[name]
        e[edge], e[edge[::-1]] = F(j), F(-j)
        ell = lap(p.chart, e)
        assert -3 * ell[dl] + lap(p.chart, ell)[dl] == part
    assert -4 + F(160, 81) == -F(164, 81)
    # The same labels recur. Each arm holds its own exterior.
    g = pi / 4
    for i, d in enumerate((0, 2 / 27)):
        w = hypot(g, d)
        hop = (g * sin(w) / w) ** 2
        target = [hop, 0.5 - hop * d / g, (g * sin(2 * w) / w) ** 2]
        for result in (receipt, actual):
            np.testing.assert_allclose(
                result["active_parked_DL"][i], target, rtol=0, atol=2e-13
            )


def test_work_at_same_detector_spectrum():
    panel, dist, labels = iw.setup()
    options = dict(iw.links(panel, labels))
    saved = json.loads(iw.OUT.read_text())
    active = saved["two_writes"]
    assert saved["extra_turns"] == list(map(list, iw.EXTRA))
    edges = [options[name][0] for name in ("AB", "DL")]
    for t, record in zip((0, -3, -6), [active, *saved["controls"]], strict=True):
        row = iw.changed(panel, dist, labels, options, t)
        assert record["extra_multiplier"] == t
        assert record["AB_DL"] == row["AB_DL"] == active["AB_DL"]
        assert (
            record["first_free"] == row["first_free"] == [str(F(-37 - t, 18)), "-19/9"]
        )
        np.testing.assert_allclose(
            row["active_parked_DL"], active["active_parked_DL"], atol=1.0e-13, rtol=0
        )
        # Check the local mixed term directly from pre-inverse magnetic amplitudes.
        g = panel.chart
        turns = [(*iw.wave.link(a, b), v) for a, b, v in iw.LOOPS]
        turns.extend((*iw.wave.link(a, b), t * v) for a, b, v in iw.EXTRA)
        e = iw.fr.outside.launch(panel, iw.fr.TYPES, turns)
        for edge in edges:
            iw.fr.outside.add(e, edge, -4)
        one, mag = iw.wave.advance(g, e, [F()] * len(g.area))
        two, mag = iw.wave.advance(g, one, mag)
        total = F()
        for edge in edges:
            i, j = g.index[edge], g.index[edge[::-1]]
            mixed = mag[i] / (3 * g.area[i]) - mag[j] / (3 * g.area[j])
            total += 4 * (2 * two[edge] + 4 - mixed) / 108
        assert total == F(-3 - t, 486) == F(record["work"]) == F(row["work"])
        for reading in (record, row):
            assert abs(reading["inferred_work"] - float(total)) < 1e-13
            assert abs(reading["spectral_k"] - 1 / 27) < 1e-13
            for p1, _, p2 in reading["active_parked_DL"]:
                omega = iw.half_gap(p1, p2)
                assert abs(omega * np.sqrt(p1) / sin(omega) - pi / 4) < 1e-13
            lo, hi = reading["interval_k"]
            assert 0.0368 < lo < 1 / 27 < hi < 0.0373
