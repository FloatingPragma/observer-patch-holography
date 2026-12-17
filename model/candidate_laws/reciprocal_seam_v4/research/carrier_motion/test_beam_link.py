"""Independent null-cone integration and controls on the crossed comparison."""

import json
from itertools import product
from math import pi

import numpy as np
from scipy.integrate import quad

from . import beam_link as calc
from .test_motion import same, saved


def test_receipt_and_frozen_contact():
    raw = saved("beam_link")
    same(calc.make(), raw)
    cal = json.loads(calc.source.FILES[2].read_bytes())
    cal["sweeps_0_to_4_XY"] = np.full((5, 4, 2, 2), 0.5).tolist()
    cal["h"] = [0.0] * 5
    assert calc.compare(cal, saved("crossed_beams"), 2048, 1.0)["weighted_modular"] == 0
    assert raw["aperture_domain_bound"] < 0.202


def test_six_full_cones():
    # Give each cone an independent unknown initial segment and evaluate
    # its full integral. No signal on the initial segment is required.
    item = saved("beam_link")
    h = item["spacing"]
    star = 8 * h
    t, x = np.arange(-1, 2), np.array([1, -2, 1])
    rng = np.random.default_rng(65)
    for panel in item["cuts"]:
        c = panel["cosine"]
        central = []
        for sign, key in [(1, "plus"), (-1, "minus")]:
            mean = 1 - sign * (1 + c) + (1 + c + c * c) / 3
            check = []
            for a in star + t * h:
                r, s = rng.normal(size=2)

                def modular(u, r=r, s=s, a=a, mean=mean):
                    before = quad(lambda y: y**3 * (u - y) * (r + s * y), 0, a - h)[0]
                    during = quad(lambda y: y**3 * (u - y) * mean, a - h, u)[0]
                    return 2 * pi * (before + during)

                check.append(x @ np.array([modular(a + z * h) for z in t]))
            np.testing.assert_allclose(check, panel[key], rtol=0, atol=1e-13)
            central.append(np.array(check) @ x)
        assert abs((central[0] - central[1]) / star - panel["weighted_modular"]) < 1e-13
        assert abs(panel["weighted_modular"] + 24 * pi * h**4 * (1 + c)) < 1e-13
    assert (
        abs(
            item["required_eta_times_B"] / (2 * pi)
            - saved("crossed_beams")["predicted_contrast"]
        )
        < 1e-13
    )


def test_quadratic_improvement_and_caps():
    item = saved("beam_link")
    h = item["spacing"]
    a = 7 * h
    z = np.arange(-1, 2) * h
    f = np.column_stack((2 + 3 * z - 5 * z * z, z * z, 3 * z + 2))

    # Independent polynomial derivatives of the three profiles.
    def stress(y):
        ans = 0.0
        for sign, (p, q, r) in [(1, (2, 3, -5)), (1, (0, 0, 1)), (-1, (2, 3, 0))]:
            ans += sign * (
                (q + 2 * r * y) ** 2
                - ((q + 2 * r * y) ** 2 + 2 * r * (p + q * y + r * y * y)) / 3
            )
        return ans

    direct = (
        2
        * pi
        * quad(lambda y: (a + y) ** 3 * (h - abs(y)) * stress(y), -h, h, points=[0])[0]
    )
    assert abs(calc.tent(f, a, h)[0] - direct) < 1e-15
    p, q = item["changed_waveform_control"]
    assert abs(p["weighted_modular"] - item["cuts"][0]["weighted_modular"]) < 1e-12
    assert abs(q["weighted_modular"] - item["cuts"][-1]["weighted_modular"]) > 0.00026


def test_bounds_and_midpoints():
    item = saved("beam_link")
    h = item["spacing"]
    a = 9 * h
    z = 2 * np.arange(-1, 2) * h
    f = np.column_stack((z, (1 - z * z) / 2, (1 + z * z) / 2))
    base = calc.tent(f, a, h)[0]
    err = max(
        abs(calc.tent(f + 1e-6 * np.reshape(signs, (3, 3)), a, h)[0] - base)
        for signs in product([-1, 1], repeat=9)
    )
    assert 0 < err * 8 / (8 * h) < item["profile_error_1e_minus_6"] < 0.0001
    for row in item["midpoint_control"]:
        A, B, C = row["secants"]
        assert A < 0 and B < 0 and C < 0
        assert B == (A + C) / 2
        assert row["slope_per_drive"] == -2
        assert abs(2 * (C - A)) <= -2 * B
