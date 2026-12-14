import json
from math import hypot

import numpy as np
import pytest

from . import moving_volume as m

DATA = json.loads(m.OUT.read_bytes())


def test_direct_clock_slice_and_volume():
    assert m.read() == DATA
    t = DATA["last_shared_chart_time"]
    assert t == 10237
    for fit in DATA["fits"]:
        s = fit["direction"]
        w = s * 0.04 / 13951
        pts = np.array(m.d.placement(530 - 20 * s)) / 1000

        def volume():
            return abs(np.linalg.det(pts[[4, 2, 3]])) / 6

        start = volume()
        pts[2, 2] += w * t / hypot(1, w)
        pts[3, 2] = -pts[2, 2]
        for field, value in (
            ("volume_end", volume()),
            ("fractional_change", volume() / start - 1),
        ):
            lo, hi = np.array(fit[field]) / DATA["interval_unit"]
            assert lo - 1e-12 <= value <= hi + 1e-12 and hi - lo < 3e-10


def test_all_boundary_pairs_at_unequal_clock_indices():
    _, panel, _ = m.d.records()
    h = panel["productive_ticks"]
    for s in (-1, 1):
        paths = []
        for i, p in enumerate(m.d.placement(530 - 20 * s)):
            n = np.arange(h[i] + 1)
            w = {2: s, 3: -s}.get(i, 0) * 0.04 / 13951
            xyz = np.tile(np.array(p) / 1000, (len(n), 1))
            xyz[:, 2] += w * n
            paths.append((hypot(1, w) * n, xyz))
        for i, (t, x) in enumerate(paths):
            arrival = panel["extra_home"]["arrivals"][i]
            after = t - m.d.order.EMISSION >= np.linalg.norm(
                x - np.array(m.d.order.HOME) / 1000, axis=1
            )
            assert np.array_equal(after, np.arange(len(t)) >= arrival)
            for j, (u, y) in enumerate(paths):
                if i == j:
                    continue
                for step in (0, 1):
                    gap = panel["direct_records"][i][j] - step
                    n = min(len(t), len(u) - gap)
                    reach = u[gap : gap + n] - t[:n] >= np.linalg.norm(
                        y[gap : gap + n] - x[:n], axis=1
                    )
                    assert np.all(reach == bool(1 - step))


def test_control_outside_selected_origins():
    _, panel, _ = m.d.records()
    with pytest.raises(AssertionError):
        m.margin(panel, 500)
    with pytest.raises(AssertionError):
        m.margin(panel, 600)
    assert m.held(panel)["compatible_signs"] == []
    # In the maximal cone about -CB, the largest N1 projection stays negative.
    assert -0.53 * (1 - 0.062**2 / 2) + 0.847 * 0.062 < -0.476
