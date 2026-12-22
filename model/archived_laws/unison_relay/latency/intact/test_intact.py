"""Independent detector and intact load checks, then enlarge the timing domain."""

import json
import numpy as np
import pytest
from flint import arb, ctx

from ....unison_reply import front
from ... import trace
from ...echo.test_echo import compare
from ...elapsed import inverse as inv
from . import inverse, runs


def saved(name):
    return json.loads((runs.HERE / name).read_bytes())


def test_repeat_and_hold():
    compare(inverse.forecast(), saved("forecast.json"))
    check = inverse.check()
    compare(check, saved("check.json"))
    assert set(check["rows"]) == {"202612393", "202612444"}
    for r in check["rows"].values():
        assert r["nominal"] and r["overlaps"] and r["phase"] == 3
    for name, count in (("receipts.json", 108), ("held_receipts.json", 36)):
        cases = saved(name)["cases"]
        assert len(cases) == count
        assert all(c["writes"] == 3 and len(c["seals"]) == 20 for c in cases.values())


def test_independent_detector_and_neutralization():
    forecast = saved("forecast.json")["rows"]
    held = saved("check.json")["rows"]
    for seed, a, d, (i, t, h) in runs.panel():
        r = forecast[str(seed)]
        assert i["initial_loads"][a] == 2
        w = front._words(i)
        # Audit both ends of each crossing from the recorded slots.
        for k, path in enumerate(r["paths"]):
            for start, end in zip(path, path[1:]):
                outgoing = w[k, start, t["lab"][k, start].tolist().index(end)]
                incoming = w[k, end, t["lab"][k, end].tolist().index(start)]
                # A double crosses a single until the final meeting with a vacancy.
                assert (outgoing, incoming) == (
                    (58, 22) if k == 2 and end == d else (68, 52)
                )
            if k < 2:
                assert w[k, path[-1], -1] // 3 % 3 == 2
                assert h[k, path[-1]] == 0
        assert abs(h[2, d]) == 1
        # A second reader works across all hands with no signs or closing meters.
        blind = (i, {name: t[name] for name in ("lab", "lo", "hi")}, np.zeros_like(h))
        control = []
        for j, (lo, hi) in enumerate(r["training"] + [held[str(seed)]["held"]]):
            value = trace.probabilities(blind, j, origin=a)[2, d]
            assert lo < value < hi
            x, y = r["nominal"][j]
            assert x - 1e-11 < value < y + 1e-11
            control.append(trace.probabilities(blind, j, origin=a, relay=False)[2, d])
            assert not lo <= control[-1] <= hi
        assert np.ptp(control) < 1e-12
        assert r["shifted_return"][0] < 1.99 < r["shifted_return"][1] < 1.991
        assert 1.9999 < r["intact"][0] < 2 < r["intact"][1]


def test_extended_scan_and_conditional_geometry():
    forecast = saved("forecast.json")["rows"]
    with ctx.workprec(144):
        for seed, a, d, (i, t, _) in runs.panel():
            r = forecast[str(seed)]
            (terms, b2), routes = inverse.path(
                front.field.layout(i),
                front._words(i)[:3],
                t["lab"][:3],
                t["lo"][:3],
                t["hi"][:3],
                a,
                d,
            )
            assert routes == r["paths"]
            assert abs(terms[1][0]) + abs(terms[2][0]) > arb("0.1")
            measured = inv.measurement(r["training"])
            # Translate the two independent arguments by exactly 21/10.
            # All frequency and derivative bounds are invariant under translation.
            for dx, dy in [(0, 1), (1, 0), (1, 1)]:
                translated = [
                    (c * ((u * dx + v * dy) * 21 / 10).exp(), u, v) for c, u, v in terms
                ]
                with pytest.raises(ValueError, match="^no compatible time pair$"):
                    inv.cover((translated, b2), measured, depth=15)
            assert d in i["neighbors"][a] or set(i["neighbors"][a]) & set(
                i["neighbors"][d]
            )
            assert len(set(i["faces"][a]) & set(i["faces"][routes[0][-1]])) == 2
            theta = (arb(5).sqrt() / 3).acos() * 180 / arb.pi()
            assert 3 * theta > 84 and theta > 41.81
            tau = arb(r["intact"][0])
            distance = (1 - (tau / 2) ** 2).sqrt()
            assert distance < arb("0.006299" if a == 0 else "0.009199")
            assert 1 - 3 * distance > arb("0.98110" if a == 0 else "0.97240")
            assert tau / (2 * (arb(8) / 9).sqrt()) > arb(
                "1.060639" if a == 0 else "1.060615"
            )
            # At sufficiently small scale the timing inequality allows a flat ball.
            chord = arb("0.001") * 2 * (theta * arb.pi() / 360).sin()
            assert 2 * (1 - chord**2).sqrt() > tau
