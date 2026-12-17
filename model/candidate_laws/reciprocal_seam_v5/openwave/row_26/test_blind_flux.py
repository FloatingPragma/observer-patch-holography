"""Check normalization from finite path counts and sensitivity to a receiver error."""

import json
from math import exp, isclose

from flint import arb, ctx

from ..row_27.relay_lapse import continuation
from . import blind_flux as b


def test_finite_normalization():
    n = 24
    a = [0] + [1] * (n - 1) + [0]
    for _ in range(2 * n * n):
        a = continuation(a)
    d = continuation(a)
    z = sum(x * y for x, y in zip(a, d, strict=True))
    with ctx.workprec(192):
        step = arb.pi() / n
        loss = 1 - arb(sum(d)) / (4 * sum(a))
        for i, j in ((4, 8), (14, 18)):
            slope = sum(z * loss / (a[k] * a[k + 1]) for k in range(i, j)) / (
                arb.pi() / 4
            )
            span = 2 * (
                (step * i).cos() / (step * i).sin()
                - (step * j).cos() / (step * j).sin()
            )
            assert abs(slope / span - step.sin() / step) < arb("1e-13")


def test_paired_prediction():
    result = b.report()
    assert result == json.loads(b.OUT.read_bytes())
    raw = json.loads(b.u.OUT.read_bytes())
    assert 1024 * exp(-2 * b.u.N * b.EPS**2) < 5e-7
    for name, intervals in result["cases"].items():
        delta = []
        for i in range(2):
            delta.append(
                sum(
                    row["sign"]
                    * (sum(row["recovered"][i][:2]) - row["recovered"][i][2])
                    * 4
                    for row in raw["cases"]
                    if row["mode"] == name
                )
            )
        for k, row in enumerate(intervals):
            assert isclose(row["unscaled_source"], sum(delta[: k + 1]), abs_tol=1e-14)
            assert (
                abs(row["prediction"] - row["spatial"])
                < row["sampling_radius"] + row["spatial_radius"]
            )
    outer = result["cases"]["load"][1]
    assert outer["prediction"] - outer["sampling_radius"] > 0.98
    assert outer["spatial"] - outer["spatial_radius"] > 0.97
    assert (
        1.25 * (outer["prediction"] - outer["sampling_radius"])
        > outer["spatial"] + outer["spatial_radius"]
    )
    assert abs(result["cases"]["transfer"][1]["prediction"]) < 0.001
