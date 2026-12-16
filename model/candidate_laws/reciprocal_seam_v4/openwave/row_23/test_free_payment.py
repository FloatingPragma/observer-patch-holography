"""Direct energy and independent response checks on the DE relay."""

from fractions import Fraction as F
import json
from math import pi

import numpy as np

from . import free_payment as fp


def energy(graph, field, b):
    # All omitted terms cancel in the instantaneous local difference.
    return sum(v**2 for v in field.values()) / 2 + sum(
        (b[i] ** 2 - b[i] * sum(field[d] for d in boundary) / 3) / graph.area[i]
        for i, boundary in enumerate(graph.boundary)
    )


def test_same_sharp_transfer_different_field_change():
    panels = fp.report()
    saved = json.loads(fp.OUT.read_text())
    for c in (-1, 0, 1):
        row = panels["settings"][str(c)]
        recorded = saved["settings"][str(c)]
        graph, q, e, b = fp.launch(c)
        # Pull the circulation columns back independently of the forward replay.
        for link, first in ((fp.DE, (-5, -2, 1)), (q, (1, 0, 1))):
            _, weights = graph.series(link, 1)
            assert tuple(18 * weights.get(graph.face(*d), 0) for d in fp.DARTS) == first
        assert row["DE"] == [-2 - c, -2, 2]
        fp.field(graph, e, b)
        before = energy(graph, e, b)
        e[fp.DE], e[fp.DE[::-1]] = F(2), F(-2)
        assert energy(graph, e, b) - before == -4 * c
        assert F(row["late_field_change"]) == -F(c, 27)
        a, x, y, z = map(F, row["Q"])
        assert x - a == F(c, 9) and z - y == -F(2, 9)
        np.testing.assert_allclose(row["late"], [0.5, 0.5, 1, 0.5], atol=1e-12, rtol=0)
        assert abs(row["late_exchange_change"]) < 1e-12
        np.testing.assert_allclose(
            [row["forecast"], row["early_ratio"]],
            -4 * c / (27 * pi),
            atol=1e-12,
            rtol=0,
        )
        for p, odd in (row["early"][:2], row["early"][2:]):
            # Early change of electric square balances the measured exchange price.
            assert abs((-8 * c / 108) * p + pi / 4 * (2 * odd - 1)) < 1e-12
        for key in ["early", "late", "forecast", "early_ratio", "late_exchange_change"]:
            np.testing.assert_allclose(
                row.pop(key), recorded.pop(key), atol=1e-12, rtol=0
            )
    assert panels == saved


def test_affine_reading_and_resolution():
    calibration = json.loads(fp.blind_gap.OUT.read_text())["measured"][:2]
    for row in fp.report()["settings"].values():
        a, x, y, z = (7 - 3 * float(v) for v in map(F, row["Q"]))
        prediction = fp.predict(calibration, x - a, z - y)
        assert abs(prediction - row["early_ratio"]) < 1e-12
        if abs(prediction) > 0.04:
            assert abs(prediction + row["early_ratio"]) > 0.094
    err = 1e-4
    rate = 1.054 * err / (0.49 - err)
    qr = 3 * err / (2 / 9 - 2 * err)
    assert abs(fp.ratio(calibration[0]) - fp.ratio(calibration[1])) < 0.0354
    assert rate + 8 / 3 * (2 * rate * (0.5 + qr) + 0.0354 * qr) < 0.00093


def test_disjoint_readings_include_a_reversed_early_signal():
    # Outside {D,E}. The merged edge at C is absent from the physical cut.
    cut = {(1597177736, 1597177784), (1597177738, 1597177785), (1597177738, 1597177741)}
    region = {fp.DE[0], 1597177736, 1597177738}
    for c, extra, magnetic in [
        (-1, 0, 0),
        (0, 0, 0),
        (1, 0, 0),
        (-1, 2, 0),
        (1, 0, F(2, 3)),
    ]:
        graph, q, e, b = fp.launch(c)
        assert {
            (x, y) for x in region for y in graph.rows[x] if y > 0 and y not in region
        } == cut | {fp.DE}
        for edge in cut:
            list(graph.series(edge, 1))
        i = graph.face(1597177412, 1597177415)
        b.extend([F(0)] * (len(graph.area) - len(b)))
        b[i] += magnetic
        for x, y in graph.boundary[graph.face(1597177736, 1597177784)]:
            e[x, y] += extra
            e[y, x] -= extra
        start = sum(e[x] for x in cut)
        origin = e[q]
        fp.field(graph, e, b)
        assert e[q] - origin == (-1 if extra or magnetic else 1) * F(c, 9)
        incident = start - sum(e[x] for x in cut)
        detector, rates = fp.release(graph, e)
        assert rates[2] > 0.998
        active = e.copy()
        active[fp.DE] = F(detector.fluxes[1][0])
        active[fp.DE[::-1]] = -active[fp.DE]
        measured = energy(graph, active, b) - energy(graph, e, b)
        fp.field(graph, active, b.copy())
        fp.field(graph, e, b)
        jump = -18 * (active[q] - e[q])
        assert jump == 4 and incident == c
        assert -jump * incident == measured == -4 * c
    assert (pi / 4) ** 2 / ((pi / 4) ** 2 + (1 / 27) ** 2) < 0.998
