"""Independent propagation, receiver back-action and generator controls."""

import json

import numpy as np
from . import read as r
from ..transfer.test_transfer import price


def inputs():
    _, start, links, faces, d, c = r.t.fixture()
    rows = list(r.trials(start, links, faces, d, c))
    condensed, _ = r.scope(links, c, rows)
    return (
        np.asarray(c, float),
        links,
        {k: np.asarray(v, float) for k, v in condensed.items()},
    )


def test_replay():
    assert (
        json.dumps(r.run(), indent=2) + "\n" == (r.HERE / "readings.json").read_text()
    )


def test_pointer():
    c, links, info = inputs()
    # 18 canonical readings followed by Q and P. Propagate each column separately.
    diff = info[664, 4]
    for j, edge in enumerate(links):
        for n in [1, 2]:
            e, b, q, p = np.split(np.eye(20), [15, 18, 19])
            q[0] += e[j]
            b -= 18 * np.outer(c[j], p[0])
            for _ in range(n):
                b -= c.T @ e / 3
                e += c @ b / 3
            q[0] -= e[j]
            b += 18 * np.outer(c[j], p[0])
            shear = (12, 44 / 3) if 664 in edge else (6, 8)
            assert q[0, 19] > 5
            q[0] -= shear[n - 1] * p[0]
            np.testing.assert_allclose(q[0, 18:], [1, 0], atol=1e-12)
            out = q[0, :18]
            target = (-2 / 25, -58 / 225) if 664 in edge else (0, 2 / 225)
            assert abs(out @ diff @ out - target[n - 1]) < 1e-12


def test_owner_generators():
    c, links, info = inputs()
    h = 1e-4

    def derivative(d, a):
        return (price(c, d, np.eye(18) + h * a) - price(c, d, np.eye(18) - h * a)) / (
            2 * h
        )

    for (i, _), d in info.items():
        slots = [j for j, pair in enumerate(links) if i in pair]
        for first in slots:
            for last in slots:
                a = np.zeros((18, 18))
                a[first, last] = a[last, first] = 1
                assert abs(derivative(d, a)) < 1e-9
    d = info[664, 4]
    assert abs(price(c, d, np.eye(18)) - 0.001268189018) < 1e-12
    # A changed magnetic gain, including a sign reversal.
    for off in (-0.1, 0.0, 0.05):
        a = np.zeros((18, 18))
        a[1, 1] = 0.5
        a[15, 15] = 0.2
        a[15, 17] = a[17, 15] = off
        assert abs(derivative(d, a) - off / 50) < 1e-10
        assert (price(c, d, np.eye(18)) + derivative(d, a) > 0) == (off >= 0)


def test_original_preparation():
    # The earlier diagonal cancellation leaves a conditional square.
    _, start, links, _, D, C = r.t.fixture()
    static, _ = r.t.static(start, links, D)
    wave = r.t.pulse(C, 4)[0] - r.t.pulse(C, 7)[0]
    j = links.index((664, 667))
    assert static[j, j] + wave[j, j] == 0
    # Every earlier static placement leaves 664 in the unused set.
    # Check the exact labels used in that construction.
    for a, b, c, d, _ in r.t.SWITCHES:
        for shift in (0, 4, 8):
            for direction in (1, -1):
                used = {
                    r.t.RING[(shift + direction * r.t.RING.index(x)) % 12]
                    for x in [a, b, c, d]
                }
                free = sorted(set(start) - used - {968, 998})
                assert free.index(664) < 3
    assert start[664] == 5 and wave[j, j] == -r.F(9, 35)


def test_passive_gap_and_control():
    # Compare all low to candidate occupation pairs on the expanded
    # stationary work grid. This test uses double precision independently.
    from itertools import product

    v = np.sqrt([128.0, 203.0]) / 6
    assert np.all(np.array([1 / 3, 7 / 18]) / v < 0.18)
    for a, b, c, d in product(range(9), repeat=4):
        if a + b > 6 or c + d > 8 or (a, b) == (c, d):
            continue
        shift = (a - c) * v[0] + (b - d) * v[1]
        m = np.clip(round(1008 * shift), -1100, 1100)
        assert abs(shift - m / 1008) > 1e-5
    # An account wide enough to trade one 4 quantum for one 7
    # preserves the total quadratic price but changes the field clock price.
    width = v[1] - v[0]
    assert abs((v[0] + width) - v[1]) < 1e-14
    assert v[1] * r.t.clock(7) - v[0] * r.t.clock(4) > width
