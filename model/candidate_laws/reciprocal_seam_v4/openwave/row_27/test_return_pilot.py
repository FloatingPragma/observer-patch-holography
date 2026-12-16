"""Pullback checks independent of the forward relay and finite resolution."""

from fractions import Fraction as F
import json

from . import return_pilot as rp


def test_registered_pilots_and_held_routes():
    doc = rp.report()
    assert doc == json.loads(rp.OUT.read_text())
    panel, _, taps = rp.prepare(1)
    g = panel.chart
    for dart, row in zip(rp.DARTS, doc["routes"], strict=True):
        i = g.face(*dart)
        assert (
            set()
            .union(*g.boundary[i])
            .isdisjoint(set().union(*panel.pairs, *taps.values()))
        )
        assert g.area[i] == (5 if dart == rp.DARTS[0] else 1)
        for edge in panel.pairs:
            assert all(not z.get(i, 0) for z in g.series(edge, 2))
        for name, tap in taps.items():
            reading = row["records"][name]
            expected = [z.get(i, F(0)) for z in g.series(tap, 4)]
            gain = list(map(F, reading["pilot"]))
            assert gain == expected
            assert list(map(F, reading["even_energy"])) == [h * h / 2 for h in gain]
            for key, blank in zip(
                ("parked", "active"), reading["blank_third"], strict=True
            ):
                m, r = map(F, reading["third"][key])
                assert r - F(blank) == F(blank) - m == gain[3]
            parked, active = (
                list(map(F, reading["third"][k])) for k in ("parked", "active")
            )
            jump = F(4, 9) if name == "P" else -F(4, 81)
            assert [a - b for a, b in zip(active, parked, strict=True)] == [jump] * 2
            assert F(reading["square_beat"]) == jump * gain[3] != 0
    assert doc["routes"][0]["records"]["P"]["square_beat"] == "56/19683"


def test_ratio_distinguishes_pilots_and_delay():
    rows = json.loads(rp.OUT.read_text())["routes"]
    error = F(1, 10**6)
    bounds = []
    for route in rows:
        _, _, x, y, z = map(F, route["records"]["P"]["pilot"])
        assert x == 0 < y
        assert (7 * z) / (7 * y) == F(route["late_ratio"])
        assert y * y - x * z != 0  # a one-write delay makes the pair nonparallel
        bounds.append((1 + z / y) * error / (y - error))
    assert (
        sum(bounds)
        < F(1, 250)
        < F(rows[1]["late_ratio"]) - F(rows[0]["late_ratio"])
        == F(101, 2268)
    )
