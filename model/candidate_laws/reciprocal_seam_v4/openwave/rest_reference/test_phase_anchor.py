"""A sharp relative output fixes a common sweep phase up to a constant."""

from itertools import product
import json
from math import hypot, pi, sin

import numpy as np
from scipy.linalg import expm
from scipy.special import j1

from ...dynamics import Sector
from . import spatial_gap as s


def test_only_one_translated_output_on_the_repeated_guide():
    # Both start even. A may take either letter right. In B their possible
    # links are still disjoint, and we impose no walls at seats 0 and 7.
    paths = []
    for a, b, c, d in product((0, 1), repeat=4):
        x, y = 2 + a, 6 + b
        assert y - x >= 3
        end = x + c * (2 * a - 1), y + d * (2 * b - 1)
        if end[1] - end[0] == 1 and end[0] % 2 == 0:
            paths.append(((x, y), end))
    assert paths == [((3, 6), (4, 5))]


def test_two_write_anchor_and_even_rephasing():
    data = json.loads(s.INPUT.read_bytes())
    assert data["manifest"] == s.PIN
    src = next(row for row in data["sources"] if row["entry"] == 1235)
    sites = src["path"][-8:]
    rates = {}
    for arm in src["settings"]:
        if arm["pattern"] != "uniform":
            continue
        base, _ = s.guide(src, arm)
        labels = dict.fromkeys(sites, 0)
        labels[sites[2]], labels[sites[6]] = 5, 4
        fields = [
            field + 3 * (sites.index(left) < 2)
            for (left, _), field in zip(base.edges, base.fluxes[0], strict=True)
        ]
        guide = Sector(base.edges, labels, fields)
        assert guide.layers == base.layers
        state = guide.launch()
        for matching in guide.layers:
            state = expm(-1j * guide._generator(matching)) @ state
        result = {
            tuple(sites.index(guide.owners[w.index(t)]) for t in (5, 4)): amp
            for w, amp in zip(guide.words, state, strict=True)
        }
        amp = result[4, 5]
        f = arm["f"]
        w = hypot(pi / 4, (2 * f + 3) / 72)
        p = (pi * sin(w) / (4 * w)) ** 2
        # Two charged hops, one neutral stay and one neutral hop.
        rates[f] = abs(amp) ** 2
        assert abs(rates[f] - p**2 / 4) < 1e-13
        assert max(abs(result[i, i + 1]) for i in (0, 2, 6)) < 1e-13

        # Counterfactual common multiplier exp(-i cos K / 2) on the whole
        # repeated sector. It preserves both branches' beat at fixed K.
        # Its first Fourier coefficient sends amplitude to forbidden (6,7).
        k = np.arange(64) * (2 * pi / 64)
        constant = np.exp(-0.5j) * amp
        assert abs(np.mean(constant * np.exp(1j * k))) < 1e-13
        shifted = np.mean(amp * np.exp(1j * (k - 0.5 * np.cos(k))))
        assert abs(shifted + 1j * j1(0.5) * amp) < 1e-13
        assert abs(shifted) ** 2 > 0.00366
    assert set(rates) == {-3, -2, -1, 0}
    assert rates[-1] - rates[0] > 0.000067
