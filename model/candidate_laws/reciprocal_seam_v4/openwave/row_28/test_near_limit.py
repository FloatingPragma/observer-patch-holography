"""Independent geometry, proper time and arrival checks on the supplied clocks."""

from decimal import Decimal as D, localcontext
import json
from math import acos, cos, pi, sin

import numpy as np

from . import near_limit as m

REC = json.loads(m.OUT.read_bytes())


def test_integers():
    assert m.run() == REC
    assert REC["arrivals_per_group"] == 168 and REC["arrival_margin_units"] == 2
    assert REC["units_per_A_initial_light_tick"] == 10**6
    for key in ("B_and_D", "C"):
        gaps = np.diff(REC[key])
        assert len(gaps) == 33 and gaps.min() >= 750000 and gaps.max() <= 1040000
    with localcontext() as ctx:
        ctx.prec = 50

        def stamp(n, h):
            return (1 - (-h * n).exp()) / h

        h = D(".008293")
        for n in range(34):
            lo, hi = m.bracket(n)
            assert lo <= 10**6 * stamp(n, h) <= hi <= lo + 1

        # AC sends at 0, 5 and 21, 27 bracket the same round trip.
        def slack(h):
            return stamp(33, h) - stamp(21, h) - stamp(10, h)

        assert slack(h) > D(".000015")
        assert slack(D(".008294")) < D("-.00019")


def test_spatial_coordinates_and_all_first_bins():
    d = json.loads(m.MARKS.read_bytes())
    a0 = 4.798293 / pi
    theta = 2.3 / a0
    phi = acos((cos(4.5 / a0) - cos(theta) ** 2) / sin(theta) ** 2)
    p = np.array(
        [
            [0, 0, 1],
            [sin(theta), 0, cos(theta)],
            [0, 0, -1],
            [sin(theta) * cos(phi), sin(theta) * sin(phi), cos(theta)],
        ]
    )
    h = 0.008293
    z = -np.expm1(-h * np.arange(34)) / h
    v = np.array(REC["B_and_D"]) / 10**6
    clocks = np.stack([z, v, np.array(REC["C"]) / 10**6, v])
    proper = -np.log1p(-h * clocks) / h
    assert np.min(np.diff(proper)) > 0
    np.testing.assert_allclose(proper[0], np.arange(34), atol=1e-12, rtol=0)
    for move in (0, 1e-6):
        # Move C off the antipode to make every shortest path unique.
        p[2] = [sin(move / a0), 0, -cos(move / a0)]
        cross = np.cross(p[:, None, :], p[None, :, :])
        distances = a0 * np.arctan2(np.linalg.norm(cross, axis=2), p @ p.T)
        if not move:
            np.testing.assert_allclose(
                distances, np.array(REC["arc_lengths"]) / 1e6, rtol=0, atol=1e-12
            )
        for group in d["groups"].values():
            for t in group["tags"]:
                i, j = [group["faces"].index(t[x]) for x in ("sender", "receiver")]
                for n in d["launches_per_sender"]:
                    arrival = clocks[i, n] + distances[i, j]
                    k = np.searchsorted(clocks[j], arrival)
                    assert k == n + t["first"]
                    assert (
                        min(arrival - clocks[j, k - 1], clocks[j, k] - arrival)
                        > 1.99e-6 - move
                    )
