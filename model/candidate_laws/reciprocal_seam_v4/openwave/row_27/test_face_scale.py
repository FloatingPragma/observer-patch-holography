"""Direct field check and independent interval calculation of the vacancy bound."""

import json
import numpy as np
import sympy as sp
from flint import arb, ctx

from . import face_scale as f
from ..row_26 import outside_words as paths


def test_calibration_and_holdouts():
    # Project both signed magnetic launches and all sharp charges on the larger chart.
    (bank, w, _), _ = f.ad.field()
    zero, one, pilot = f.traces([1, 2, 16])
    i = -(bank[:, 0] + bank[:, 1])
    j = bank[:, 0]
    taps = sp.Matrix.hstack(i, j)
    for k, source in enumerate([2 * i - j, i - j, -j, 0 * j]):
        for launch in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)):
            coeff = sp.Matrix(launch)
            field = taps.T * w * (taps * coeff - source / 3)
            assert field == one[:, k] - zero[:, k] + pilot * coeff
    assert pilot == sp.Matrix([[17, -16], [-16, 24]]) / 48

    # Unknown stable gains and offsets. Perturb both faces and clock.
    for areas, step in [
        ([1, 2, 16], f.STEP),
        ([2, 5, 14], sp.Rational(1, 4)),
        ([4, 8, 64], 2 * f.STEP),
    ]:
        a, b, z = f.traces(areas, step)
        g = sp.diag(5, 3)
        rates, changes = f.decode(g * a + sp.ones(2, 4), g * b - 2 * sp.ones(2, 4))
        assert f.scales(rates, z) == (step, areas)
        c, u, wf = rates
        assert changes[:, 0] == 2 * changes[:, 1] - changes[:, 2]  # held I
        assert changes[1, 1] == u + 2 * c
        assert step * z == sp.Matrix([[c + wf, -c], [-c, c + u]])
        if step == 2 * f.STEP:
            assert b == one and 2 * z == pilot


def test_majority_and_disagreement():
    # A second calculation of the sector rates. The mixed restriction of
    # each swap has normalized trace zero, real cycle −1/2, imaginary zero.
    table = f.channel()
    with ctx.workprec(160):
        state = list(paths.history(9))[-1]
        rows = []
        for k in range(4):
            raw = paths.trace_row(state, k, k)
            assert all(x.imag.contains(0) for x in raw)
            a, x, y, z, r, t = [x.real for x in raw]
            rows.append([a + x + y + z + r, a - r / 2, a - x - y - z + r])
            if k == 1:
                # Mixed operator norm bound even for an unaveraged input.
                assert a - r / 2 - abs(x) - abs(y) - abs(z) - abs(t) > arb(".515")
                assert min(rows[-1]) > arb(".53")
            else:
                assert min(rows[-1]) > arb(".11")
        np.testing.assert_allclose(
            np.array(rows, dtype=float), table, atol=1e-13, rtol=0
        )
        # One vacancy route to I. Occupied-pair gates on that route are unitary.
        routes = [(3,)]
        for edge in (0, 1, 2) * 3:
            routes = [
                r + (s,)
                for r in routes
                for s in ((edge, edge + 1) if r[-1] in (edge, edge + 1) else (r[-1],))
            ]
        assert [r for r in routes if r[-1] == 0] == [(3, 3, 3, 2, 2, 1, 1, 0, 0, 0)]
        assert all(abs(x - rows[0][0]) < arb("1e-30") for x in rows[0])
        h, v = rows[2:]
        a, b, c, d = h[0] - h[2], v[0] - v[2], h[1] - h[2], v[1] - v[2]
        det = a * d - b * c
        x, y = (
            arb(2).log() + 3 * arb(3).log() / 10,
            arb(2).log() / 2 + 3 * arb(3).log() / 8,
        )
        bh, bv = (x * d - b * y) / det, (a * y - x * c) / det

        def blank(row):
            return (10 * row[0] + 16 * row[1] + row[2]) / 27

        cost = blank(h) * abs(bh) + blank(v) * abs(bv)
        error = (blank(h) * (abs(b) + abs(d)) + blank(v) * (abs(a) + abs(c))) / abs(det)
        assert arb("38.68869") < cost < arb("38.68870")
        assert error < 54
        assert cost - error / 100 > arb("38.15")
        scores, floor, sensitivity = f.minimum(table)
        np.testing.assert_allclose(
            [*scores, floor, sensitivity],
            list(map(float, [bh, bv, cost, error])),
            atol=2e-9,
            rtol=0,
        )
        # A constant exterior score realizes the minimum with bI=bG=0.
        means = np.r_[0, 0, scores] @ table
        np.testing.assert_allclose(
            means[:2] - means[2], [float(x), float(y)], atol=1e-12, rtol=0
        )


def test_receipt():
    expected = json.loads(f.OUT.read_text())
    actual = json.loads(json.dumps(f.report(), default=str))
    for name in (
        "by_sector",
        "blank",
        "minimum_mean_disagreement",
        "conditional_error_cost",
        "score_H_V_relative_G",
    ):
        np.testing.assert_allclose(
            actual.pop(name), expected.pop(name), atol=1.1e-8, rtol=0
        )
    for key in ("binary", "ternary"):
        np.testing.assert_allclose(
            actual["frequency_slopes"].pop(key),
            expected["frequency_slopes"].pop(key),
            atol=1.1e-12,
            rtol=0,
        )
    assert actual == expected


def test_response_precision():
    with ctx.workprec(100):
        rates = [arb(1) / 9, arb(1) / 18, arb(1) / 144]
        eps = arb("1e-5")
        step = (rates[0] + arb(0, eps)) / (arb(1) / 3 + arb(0, eps))
        assert abs(3 * step - 1) < arb(".00013")
        for k, r in enumerate(rates, 1):
            assert abs((3 * step) ** 2 * r / (r + arb(0, k * eps)) - 1) < arb(".005")
