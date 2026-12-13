"""Independent link implementation and controls for the moving marker."""

from pathlib import Path
import json
from math import pi, hypot, sin, cos
import numpy as np
from ...runner import check
from . import visibility as m

RECORD = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_bridge_and_full_sweep():
    check(m.read(), RECORD)
    g = RECORD["bridge"]
    assert g["pass_rate"] > 0.83333 > g["copy_occupancy"] > g["copy_both"]
    assert len(RECORD["layers"]) == 9 and len(RECORD["edges"]) == 75
    for row in RECORD["trials"]:
        assert row["coverage"] >= 1 - 1e-10
        assert row["sum_contrast"] >= RECORD["contrast_floor"]
        assert row["strongest_tv"] >= RECORD["tv_floor"] > 0.01388


def test_pair_inequality_and_sharp_saturation():
    rng = np.random.default_rng(144)
    for t in (0, 0.1, 0.5, 0.75, 1):
        a, b = np.sqrt([1 - t, t])
        rotation = np.array([[a, 1j * b], [1j * b, a]])
        for i in range(20):
            v = rng.normal(size=2) + 1j * rng.normal(size=2) if i else np.array([0, 1])
            x = rotation @ v
            j, k = abs(v[0] * v[1]), abs(x[0] * x[1])
            lower = a * b * np.vdot(v, v).real
            assert j + k >= lower - 1e-13
            if not i:
                assert abs(j + k - lower) < 1e-14


def test_independent_propagation_and_two_colour_basis():
    _, links = m.wiring()
    s, sites = m.release(links, m.guide(links), 3)
    # Independent local gate using the fact that the deeper site costs one extra unit.
    d = 1 / 216
    w = hypot(pi / 4, d)
    gate = np.exp(-1j * (pi / 4 + d)) * (
        cos(w) * np.eye(2) - 1j * sin(w) / w * np.array([[-d, -pi / 4], [-pi / 4, d]])
    )
    ix = {a: i for i, a in enumerate(sites)}
    depth = {0: 0}
    for a, b in m.guide(links):
        depth[b] = depth[a] + 1
    assert [round(x * 108) for x in s.electric] == [depth[i] for i in sites]
    v = s.launch()
    for n in range(38):
        for row in RECORD["trials"]:
            j = n - row["start"]
            if 0 <= j < len(s.layers):
                idx = np.array(
                    [[ix[a], ix[b]] for a, b in [s.edges[k] for k in s.layers[n % 9]]]
                )
                np.testing.assert_allclose(
                    m.analyzer(v, idx), row["readings"][j][0], rtol=0, atol=1e-13
                )
        nxt = v * np.exp(-1j * s.electric)
        for k in s.layers[n % 9]:
            a, b = s.edges[k]
            i = [ix[a], ix[b]]
            nxt[i] = np.exp(-1j * depth[a] / 108) * gate @ v[i]
        v = nxt
    np.testing.assert_allclose(v, s.evolve(38), atol=2e-13, rtol=0)
    # Copying the private colour into an unread register erases its X answer.
    for sign in (1, -1):
        left, right = v / np.sqrt(2), sign * v / np.sqrt(2)
        assert abs(np.linalg.norm((left + sign * right) / np.sqrt(2)) ** 2 - 1) < 1e-13
        assert abs((np.vdot(left, left) + np.vdot(right, right)).real / 2 - 0.5) < 1e-13
