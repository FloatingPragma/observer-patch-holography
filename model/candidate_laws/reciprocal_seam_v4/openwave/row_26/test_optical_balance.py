"""Independent response, integration and reference-subtraction checks."""

import json
from math import isclose, log, pi

import numpy as np
import pytest
from scipy.integrate import quad

from . import optical_balance as b


def test_flags_and_required_heat_trace():
    data = b.report()

    def compare(left, right):
        if isinstance(left, dict):
            assert left.keys() == right.keys()
            for key in left:
                compare(left[key], right[key])
        elif isinstance(left, list):
            for a, c in zip(left, right, strict=True):
                compare(a, c)
        elif isinstance(left, float):
            assert isclose(left, right, rel_tol=2e-13, abs_tol=1e-15)
        else:
            assert left == right

    compare(data, json.loads(b.OUT.read_bytes()))
    rows = data["source_and_required_responses"]
    for name, groups in rows.items():
        for location, t in groups.items():
            n = "GHI" if location == "HGI" else "BFA"
            area = t["required_eta_area_slope_at_fixed_volume"]
            assert (area == 0) == (name.endswith("_only") and n not in name)
            assert isclose(
                t["required_eta_times_limit_s_delta_H_D_at_fixed_volume"],
                -area / (16 * pi),
            )
    area = rows["opposite"]["HGI"]["required_eta_area_slope_at_fixed_volume"]
    assert isclose(area, 3 * log(3) / 10 * (900029 / 121529856))
    assert area == -rows["opposite"]["FBA"]["required_eta_area_slope_at_fixed_volume"]
    assert all(data[k] is None for k in data if k.startswith("v4_"))


def test_clock_and_shape_controls():
    d = b.report()["controls"]
    exact, bad_h, bad_z = [
        d[key] for key in ("exact", "same_clock_ratio_isotropic", "same_shear")
    ]
    for case in (exact, bad_h):
        assert isclose(case["clock_ratio_log_derivative"], 8 / 5)
    assert not isclose(bad_z["clock_ratio_log_derivative"], 8 / 5)
    np.testing.assert_allclose([e["inward"] for e in exact["profile"]], [16, 64 / 9, 4])
    for target, missing_h, missing_z in zip(
        exact["profile"], bad_h["profile"], bad_z["profile"], strict=True
    ):
        assert target["H"] == missing_z["H"] > 0 and missing_h["H"] == 0
        assert target["D"] == 1 and missing_z["D"] > 1
    assert bad_h["profile"][0]["D"] < 0 < 1 < bad_h["profile"][-1]["D"]


def test_propagated_bound_from_perturbed_profiles():
    # Directly solve the two residual integral equations on a nontrivial band.
    for u, v in [(0.12, 0.77), (0.51, 0.92)]:
        for r in np.linspace(u, v, 7):

            def integral(f, last=v):
                return quad(f, u, last)[0]

            q = b.q
            dy = integral(lambda x: x / q(x) ** 3)
            w = b.weights(u, v, r)
            f = r**3 / q(r)
            assert isclose(w["H"], 6 * f * integral(lambda x: q(x) / x))
            assert isclose(
                w["m"],
                abs(1 - 2 * r * r) / q(r) ** 2
                + f * integral(lambda x: (1 + 1 / (q(x) * dy)) / (x * x * q(x) ** 3)),
            )
            assert isclose(w["delta_Z"], f / dy)
            for em, eh, ez in [
                (0.01, 0.03, 0.02),
                (0, 0, 0.04),
                (0.04, 0, 0),
                (0, 0.04, 0),
            ]:

                def a(x):
                    return em * np.sin(15 * x)

                def p(x):
                    return integral(
                        lambda t: -6 * q(t) * eh * np.cos(4 * t) / t
                        - a(t) / (t * t * q(t) ** 3),
                        x,
                    )

                c = (
                    ez
                    - integral(
                        lambda x: x * p(x) / q(x) ** 3 - a(x) / (x * x * q(x) ** 4)
                    )
                ) / dy
                diff = f * (p(r) + c) - (1 - 2 * r * r) * a(r) / q(r) ** 2
                assert (
                    abs(diff) <= em * w["m"] + eh * w["H"] + ez * w["delta_Z"] + 1e-13
                )
    for args in [(0, 0.4, 0.2), (0.3, 0.3, 0.3), (0.2, 1, 0.5), (0.2, 0.3, 0.5)]:
        with pytest.raises(ValueError):
            b.weights(*args)
