"""Direct sharp label and field replay. No resonance or angle inference in the pilot."""

from functools import lru_cache
from itertools import combinations
import json
import math

import numpy as np
import pytest

from . import weak_reflection as w
from ...dynamics import Sector


def test_directed_taps_and_response():
    saved = json.loads(w.OUT.read_text())
    live = w.report()
    assert saved.keys() == live.keys()
    assert saved["manifest"] == live["manifest"] and saved["sample"] == live["sample"]
    src = json.loads(w.guide.IN.read_text())
    spec = json.loads(w.guide.OUT.read_text())
    for name, entry in live["entries"].items():
        homes = spec["entries"][name]["owners"]
        rows = spec["rows"][name]
        ports, a = w.guide.chart(rows, homes)
        edge = tuple(homes[3:5])
        for arm in ("main", "double", "turned"):
            item = entry[arm]
            held = saved["entries"][name][arm]
            assert item["change"]["F"] == pytest.approx(
                -2 * item["change"]["R"], abs=2e-18
            )
            assert held["incident"] == item["incident"]
            assert item["R_minus_F"] == pytest.approx(held["R_minus_F"], abs=1e-17)
            slot = item["slot3"]
            home = ports[homes[2]][slot]
            dest = ports[edge[0]][item["slot4"]]
            # Direct first B -> E, then second E -> B -> E including the pilot.
            potential = item["flux"] * home / a
            first = {n: k @ potential / 3 for n, k in ports.items()}
            for v in first.values():
                assert np.array_equal(v, v.round())
            curl = sum(ports[n].T @ v for n, v in first.items()) / 2
            e = int(first[edge[0]][item["slot4"]])
            assert e == item["incident"]

            def second(add):
                post = potential - (curl + add * dest) / (3 * a)
                return first[homes[2]][slot] + home @ post / 3

            echo = {d: second(d) - second(0) for d in (-3, 0, 3)}
            for label in ("F", "R"):
                pair = []
                for sign in (-1, 1):
                    p = labels(src, label, sign)
                    pair.append(expect(edge, e, echo, p, w.P, w.P))
                    assert abs(expect(edge, e, echo, p, 0, 0)) < 1e-15
                assert pair == pytest.approx(item["signed"][label], abs=2e-15)
                assert pair == pytest.approx(held["signed"][label], abs=2e-15)
            p, q = (labels(src, "F", s) for s in (-1, 1))
            for options in [(0, w.P), (w.P, 0)]:
                assert (
                    abs(
                        expect(edge, e, echo, p, *options)
                        - expect(edge, e, echo, q, *options)
                    )
                    < 1e-15
                )
        assert entry["turned"]["R_minus_F"] > 6e-10
        s = entry["main"]["R_minus_F"]
        if name == "1235":
            assert 1e-8 < s < 1.1e-8
            assert 1.82 < entry["double"]["R_minus_F"] / s < 1.83
        else:
            assert s == entry["double"]["R_minus_F"] == 0


def labels(src, label, sign):
    def mat(key):
        r = src["directions"][key]
        a, b = np.asarray(r["numerator"]).reshape(2, 20, 20)
        return (a + 1j * b) / r["denominator"]

    m = mat("F") if label == "F" else mat("W") - mat("F")
    p = np.eye(20) / 20 + sign * m / 4096
    assert np.linalg.eigvalsh(p).min() > 0
    return [
        (3 in t, 4 in t, p[i, i].real) for i, t in enumerate(combinations(range(6), 3))
    ]


@lru_cache(None)
def transfer(edge, e, x, y):
    sector = Sector((edge,), dict(zip(edge, (x, y), strict=True)), (e,))
    return [
        (v[0] - e, abs(z) ** 2)
        for v, z in zip(sector.fluxes, sector.evolve(1), strict=True)
    ]


def expect(edge, e, echo, p, left, right):
    def weak(on, t):
        return ((4, 1 - t), (5, t)) if on else ((0, 1),)

    return sum(
        s * mass * q * r * prob * echo[k] / 2
        for s in (-1, 1)
        for a, b, mass in p
        for x, q in weak(a, left)
        for y, r in weak(b, right)
        for k, prob in transfer(edge, s * e, x, y)
    )


def test_native_exposure():
    from ...charts import pulse

    assert abs(pulse(1, math.pi / 6)[4, 3]) ** 2 == pytest.approx(w.P, abs=1e-14)
