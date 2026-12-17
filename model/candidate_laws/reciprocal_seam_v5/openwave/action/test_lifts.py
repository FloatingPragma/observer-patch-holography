"""Finite sharp aliases and an invisible block phase on simultaneous gates."""

import json
from itertools import pairwise
from math import hypot, pi

import numpy as np
import pytest
from flint import arb, ctx
from scipy.linalg import expm

from ..baryons import guide
from . import lifts as l


def test_uniform_alias_and_partial_fit():
    saved = json.loads(l.FILE.read_bytes())
    data = l.report()
    assert saved == json.loads(json.dumps(data))
    assert data["compatible"] == [((0, 1), (0, 1), (0, 1))]
    rows = l.shortest()
    with ctx.workprec(128):
        g, chi, errors = l.wrong(rows)
        assert g > 35000 and chi > 413
        assert max(abs(e) for pair in errors[:2] for e in pair) < arb("5.1e-8")
        assert errors[-1][0] < arb("-.43") and errors[-1][1] < arb("-.74")
        for row in rows:
            g = arb.pi() / 4
            w = (g * g + arb(row.q**4) / (216**2)).sqrt()
            for n, y in enumerate((row.p, row.y), 1):
                assert abs((g * (n * w).sin() / w) ** 2 - y) < arb("1.75e-7")


def branch(sector, k):
    """High eigenprojector on 45/54 blocks exchanging squared fluxes 0 and 9."""
    i, j = sector.edges[k]
    f = np.asarray(sector.fluxes)[:, k] ** 2
    perm = sector.swaps[k]
    selected = np.array(
        [
            {w[i], w[j]} == {4, 5} and {u, v} == {0, 9}
            for w, u, v in zip(sector.words, f, f[perm], strict=True)
        ]
    )
    g, d = pi / 4, 1 / 24
    x = np.eye(len(f))[perm]
    z = np.diag(1 - 2 * f / 9)
    return np.diag(selected) @ (np.eye(len(f)) - (g * x + d * z) / hypot(g, d)) / 2


def test_invisible_lift_on_every_layer_and_half_time_control():
    links, _, _ = guide.registration()
    edges = sorted(pairwise(range(10)), key=links.__getitem__)
    word = (4, 4, 4, 5, 4, 4, 4, 5, 4, 4)
    sector = guide.v5.Sector(edges, dict(enumerate(word)), [0] * 9)
    assert len(sector.words) == 45
    for layer in sector.layers:
        h = sector._generator(layer)
        phases = [branch(sector, e) for e in layer]
        for p in phases:
            np.testing.assert_allclose(p @ p, p, atol=1e-14)
            np.testing.assert_allclose(h @ p, p @ h, atol=1e-14)
        if layer == sector.layers[0]:
            assert len(phases) == 2 and np.trace(phases[0] @ phases[1]) > 0.99
        alt = h + 2 * pi * sum(phases)
        np.testing.assert_allclose(expm(-1j * h), expm(-1j * alt), rtol=0, atol=1e-13)
    pair = guide.v5.Sector([(0, 1)], {0: 4, 1: 5}, [0])
    h = pair._generator([0])

    def hit(m):
        return abs(expm(-0.5j * (h + 2 * pi * m * branch(pair, 0)))[1, 0]) ** 2

    assert hit(0) == pytest.approx(0.146425202284, abs=1e-12)
    assert hit(1) == pytest.approx(0.850768219443, abs=1e-12)
    assert hit(2) == pytest.approx(hit(0), abs=1e-13)
