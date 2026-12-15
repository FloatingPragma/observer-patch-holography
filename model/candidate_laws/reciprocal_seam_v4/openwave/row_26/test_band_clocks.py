import json
from math import exp, isclose
from . import band_clocks as b


def test_analytic_targets():
    raw = json.loads(b.OUT.read_bytes())
    for case in raw["bands"]:
        u, v = case["u"], case["v"]
        assert case["blank_window"] < 0.28
        targets = dict(
            unit=1.0,
            reversed=-1.0,
            unchanged=0.0,
            same_returns=u * v * (1 + (v * v + u * v + u * u) / 3 - u * (u + v)),
        )
        for label, exact in targets.items():
            val = b.run(u, v, label, 256)
            assert isclose(
                val["normalized"], case["controls"][label]["normalized"], abs_tol=1e-10
            )
            assert abs(val["normalized"] - exact) < 2e-6
            assert abs(b.run(u, v, label, 1024)["normalized"] - exact) < 1.5e-7


def test_clock_scales_and_error():
    for u, v in b.BANDS:
        z, t = b.contrast(u, v, "unit")

        def readings(scale, s):
            return [scale * exp(d * s) for d in (-0.001, 0.001)]

        recovered = b.readouts(
            readings(7.1, 4.0), readings(3.2, z + 4.0), readings(0.5, t), 0.001
        )
        for measured, want in zip(recovered, (z, t), strict=True):
            assert abs(measured - want) < 1e-11
        # Fixed source-independent multipliers cancel, an altered calibration does not.
        wrong = b.readouts(
            readings(7.1, 4.0), readings(3.2, z + 5.0), readings(0.5, t), 0.001
        )
        assert isclose(wrong[0], z + 1)
        dz, db, dm = 0.01, 0.02, 0.003
        w = b.atanh(v) - b.atanh(u)
        change = b.estimate(u, v, (dz, db / w), 2 * v * dz + (1 - 3 * u * u) * db + dm)
        assert isclose(change, b.error(u, v, dz, db, dm))
