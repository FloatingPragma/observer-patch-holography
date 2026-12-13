"""Direct full-word comparison on a small asymmetric guide and source replay."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import Sector, RATE
from ..charged_guide.charged import Flight
from . import bound as m


@pytest.mark.parametrize("sign", [1, -1])
def test_full_generators(sign):
    edges = [(2, 3), (0, 1), (1, 2), (3, 4)]
    service = Sector(edges, dict(enumerate([1, 2, 3, 5, 0])), [3, 1, 2, 0])
    space = m.Space(0, 4)
    plans = [[edges[j][0] for j in layer] for layer in service.layers]
    generators = [service._generator(layer) for layer in service.layers]
    n = 4 * space.size
    projection = np.zeros((120, n))
    positions = []
    for j, word in enumerate(service.words):
        occupied = np.flatnonzero(word)
        positions.append(occupied.sum())
        lower = list(occupied).index(word.index(5))
        parity = sum(a > b for a, b in combinations([x for x in word if 0 < x < 5], 2))
        projection[j, 4 * int(m.indices(occupied)) + lower] = sign**parity / np.sqrt(6)
    # Compression pays the exterior vacancy exchanges at either launch edge.
    mean = np.mean(generators, axis=0) + np.diag(
        [RATE / len(plans) * ((w[0] != 0) + (w[-1] != 0)) for w in service.words]
    )
    ground, values = space.ground(len(plans), sign)
    state = projection @ ground.ravel()
    np.testing.assert_allclose(mean @ state, values[0] * state, atol=1e-12, rtol=0)
    ref = np.linalg.eigvalsh(projection.T @ mean @ projection)
    np.testing.assert_allclose(ref[:2], values, atol=1e-12, rtol=0)
    if sign == 1:
        assert abs(np.linalg.eigvalsh(mean)[0] - values[0]) < 1e-12
    us = [expm(-1j * h) for h in generators]
    cal = m.recoil(space, ground, len(plans), plans[0])
    x = np.array(positions)
    readings = []
    for k in m.KICKS:
        kicked = state * np.exp(1j * k * x)
        assert (
            abs(
                np.vdot(kicked, mean @ kicked)
                - values[0]
                - cal["average_price_coefficient"] * (1 - np.cos(k))
            )
            < 1e-12
        )
        readings.append((x / 4) @ abs(us[0] @ kicked) ** 2)
    assert (
        abs(
            (readings[1] - readings[2]) / 2
            - cal["first_odd_coefficient"] * np.sin(m.KICKS[1])
        )
        < 1e-12
    )
    phase = np.exp((-1j / m.DEN) * space.cost)
    reduced = np.eye(n, dtype=complex).reshape(space.size, 4, n)
    full = projection
    for plan, u in zip(m.layers_for(space, plans) * 2, us * 2, strict=True):
        m.step(reduced, plan, phase, sign)
        full = u @ full
        np.testing.assert_allclose(
            projection @ reduced.reshape(n, n), full, rtol=0, atol=5e-13
        )


def test_remote():
    # Check tracing the translated lower against the old six-colour implementation.
    layers = m.setup()[2]
    width = 9
    lo, hi = m.CENTER - 4, m.CENTER + 4
    space = m.Space(lo, hi)
    ground, _ = space.ground(len(layers), 1)
    triples = list(combinations(range(lo, hi + 1), 3))
    lookup = {t: i for i, t in enumerate(triples)}
    flight = Flight(*m.cone(lo, hi, layers), triples)
    a = np.zeros((len(triples), width), complex)
    for i, x in enumerate(space.x.T):
        for r, y in enumerate(x):
            a[lookup[tuple(np.delete(x, r))], y - lo] = ground[i, r] * np.exp(
                1j * m.KICKS[1] * x.sum()
            )
    for layer in layers:
        flight.step(layer)
    p = abs(flight.v[:, :, 0] @ a) ** 2
    assert (
        abs(
            p[flight.x[2] - flight.x[0] < 7].sum()
            - m.remote(layers, width=width, stops=1)["positive_seven"][-1]
        )
        < 1e-12
    )


def test_source():
    data, _, layers, _ = m.setup()
    receipt = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    assert receipt["manifest_sha256"] == data["manifest_sha256"]
    assert receipt["guide_sha256"] == m.GUIDE_SHA
    assert receipt["launch"] == data["source_offsets"][m.CENTER - 6 : m.CENTER + 7]
    m.check(m.remote(layers), receipt["remote"])
    for t in receipt["trials"]:
        trials = t["studies"]
        ref = m.simulate(t["width"], layers, stops=2)
        for name, study in trials.items():
            m.check(ref["studies"][name], dict(study, series=study["series"][:3]))
        a = trials["1"]["series"]
        assert len(a) == 13
        assert min(s["all_seven"][1] for s in a) > 0.59
        assert a[-1]["all_seven"][3] < 0.016
        if t["width"] == 13:
            assert min(s["all_seven"][1] for s in a) > 0.723
            assert a[-1]["compact_1"][1] - a[-1]["compact_1"][2] > 0.58
            b = trials["reversed"]
            m.check(b["calibration"], trials["1"]["calibration"])
            m.check(b["series"][0], a[0])
            assert a[-1]["all_seven"][1] - b["series"][-1]["all_seven"][1] > 0.72
            d = (
                np.array([s["positive_seven"][1] for s in a])
                - receipt["remote"]["positive_seven"]
            )
            assert abs(d[0]) < 1e-12 and d[-1] > 0.61
            assert all(a[-1][f"charge_{r}"][1] < -0.12 for r in (1, 2, 3))
            assert 0.1612 < a[-1]["isolated_seven"][1] < 0.1613
            assert (
                abs(
                    a[-1]["isolated_seven"][1] - receipt["remote"]["positive_seven"][-1]
                )
                < 1e-4
            )
            assert 0.0294 < a[-1]["guarded_seven"][1] < 0.0295
        for study in trials.values():
            for s in study["series"]:
                gap = (
                    m.DEN * np.array(s["electric"])
                    - s["diameter"]
                    - 3 * np.array(s["middle_gap"])
                ) / 8
                np.testing.assert_allclose(gap, s["exterior_gap"], atol=2e-12, rtol=0)
                assert np.all(
                    np.array(s["isolated_seven"]) + s["guarded_seven"] <= gap + 1e-12
                )
