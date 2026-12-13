"""Check the conditional phase identity and completeness of the six comparisons."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

from ...runner import check
from . import vertex as m

REC = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
CHART = REC["chart"]


def test_source_and_controls():
    check(m.read(), REC)
    for name, v in REC["results"].items():
        h = np.array(v["profile"])
        for key, p in v["experiments"].items():
            scale = 1.25 if name == "fine" and key == "short" else 1
            np.testing.assert_allclose(
                p["mean_by_cut"], scale * h / 108, atol=1e-14, rtol=0
            )
            assert abs(p["chi"] - scale / 108) < 1e-14
            assert (
                abs(p["two_site_phase"] - 32 * scale / 108 + (key == "pair") / 54)
                < 1e-13
            )
            target = np.zeros(6)
            if key == "pair":
                target[2] = 1 / 27
            np.testing.assert_allclose(p["tiles"], target, atol=1e-13, rtol=0)
            assert p["min_visibility"] > 0.000261
    eps = 1e-8
    angle = np.arcsin(3 * np.sqrt(2) * eps / 0.00026)
    assert 2 * angle / 16 < 0.000021 and 4 * angle < 0.00066
    assert REC["results"]["broad"]["gains"][1] > 1.45


def test_exactly_the_six_connected_components():
    pairs = list(combinations(range(6), 2))
    additive = sp.zeros(15, 10)
    for i, (a, b) in enumerate(pairs):
        additive[i, a] = additive[i, 4 + b] = 1
    connected = sp.zeros(6, 15)
    for i, (a, b) in enumerate(m.TILES):
        for dx in (0, 1):
            for dy in (0, 1):
                connected[i, pairs.index((a + dx, b + dy))] = 1 if dx != dy else -1
    assert connected * additive == sp.zeros(6, 10)
    assert additive.rank() == 9 and connected.rank() == 6
    # Pair-sensitive control is invisible on every balanced one-lower word.
    fields = np.array([np.where(np.arange(5) < j, 2, -2) for j in range(6)])
    for h in m.WAVES.values():
        for q in (-1, 0, 1):
            assert not m.change("pair", fields + q * h).any()


def test_arbitrary_incident_preparation_and_unknown_reference():
    # Independent diagonal response from positions, ignoring all exterior paths.
    s, _ = m.d.sector(CHART, np.zeros(5, int))
    order = m.order(s)
    rng = np.random.default_rng(23)
    x = rng.normal(size=(15, 4)) + 1j * rng.normal(size=(15, 4))
    x /= np.linalg.norm(x)
    for h in m.WAVES.values():
        lo, hi = m.arms(CHART, h, "registered")
        relative = (hi @ lo.conj().T)[np.ix_(order, order)]
        c = np.r_[0, h.cumsum()]
        ideal = [np.exp(-16j * (c[a] + c[b]) / 108) for a, b in m.d.PAIRS]
        np.testing.assert_allclose(
            relative / relative[4, 4], np.diag(ideal), atol=1e-13, rtol=0
        )
        for phase in (0, 0.76, 3.1):
            gates = lo, hi * np.exp(1j * phase)
            ports = m.record(gates, x, order)
            out = m.decode(ports, h)
            assert abs(out["chi"] - 1 / 108) < 1e-13
            # Keeping a copy of the arm destroys the interference.
            ports[:, 1:] = ports[:, :1] / 2
            with pytest.raises(ValueError, match="fringe"):
                m.decode(ports, h)
        with pytest.raises(ValueError, match="fringe"):
            m.decode(m.record([lo, hi], np.eye(15)[:, :1], order), h)


def test_control_exposes_a_same_side_companion():
    for name, entry in REC["results"].items():
        w, p, q = np.array(entry["experiments"]["pair"]["ports"]).T
        z = 2 * p - w + 1j * (2 * q - w)

        def shift(b):
            return -np.angle(z[m.d.PAIRS.index((1, b))] / z[m.d.PAIRS.index((0, b))])

        assert abs(shift(4) - shift(5) - 1 / 27) < 1e-13
        assert abs(sum(shift(b) for b in range(2, 6)) / 4 - 16 / 108) < 1e-13
