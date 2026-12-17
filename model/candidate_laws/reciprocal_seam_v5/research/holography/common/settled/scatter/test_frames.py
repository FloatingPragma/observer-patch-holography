"""Independent checks for four-return selection and the held speed."""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from ..journey.test_readings import assert_same
from . import frames as f


def test_receipt():
    run = f.run()
    assert_same(run, json.loads(Path(f.__file__).with_suffix(".json").read_text()))
    low, high = run["conditional_Pzz_over_rho"].values()
    assert low[1] < high[0] < high[1] < -1
    assert len(run["frames"]) == 20
    for row in run["frames"]:
        for visible, r, estimate in zip(
            row["visible"], f.R, row["ellipsoid_from_rest_signs"], strict=True
        ):
            assert visible == (estimate is not None)
            if visible:
                assert abs(estimate - r**3) < 0.002
        if not (data := row.get("measured")):
            continue
        assert data["returns"] <= data["forwards"] <= data["fixed_offers"]
        assert data["four_returns"] <= data["groups"]
        assert (
            abs(data["returns"] / data["fixed_offers"] - row["return_probability_BD"])
            < 0.00004
        )
        ret, single, group = data["cut_masses"][0]
        assert abs(group - 0.125) < 0.004
        if row["gamma"] != "1":
            assert single < ret < 0.07


def test_sign_and_price_jointly():
    sky = f.filters.sky
    for gentle in (True, False):
        for src in f.filters.survey(gentle):
            forward = f.hardware(src.code)
            for copy in (0, 1):
                # An idle launch, and each sharp BD opening. Keep the even component.
                for idx, signal in enumerate([f.delivery.idle(), *np.eye(8)[:2]]):
                    v = (
                        f.path.walk(
                            f.path.move(copy, 3) + f.path.move(0, 2) + f.path.phase(2)
                        )
                        @ signal
                    )
                    active = [forward @ f.extract(k) @ v for k in (0, 1)]
                    rate = sum(np.vdot(x, x).real for x in active) / 2
                    if not idx:
                        assert rate < 1e-23
                        continue
                    logical = f.path.BASIS.T @ v
                    u = f.s.angular(np.array([logical / np.linalg.norm(logical)]))
                    means, h = f.transform(u, src)
                    assert abs(rate - float(src.gain) * h[0] / 8) < 1e-13
                    for axis, expected in zip(sky.AXES, means[0], strict=True):
                        word, yes, no = sky.analysis(2, axis)
                        detect = f.path.walk(word)[:, 2:4]
                        hit = (
                            sum((abs((detect @ x)[yes]) ** 2).sum() for x in active) / 2
                        )
                        other = (
                            sum((abs((detect @ x)[no]) ** 2).sum() for x in active) / 2
                        )
                        assert abs(hit + other - rate) < 1e-13
                        assert abs((hit - other) / rate - expected) < 1e-12


def test_inverse_measure_and_jacobian():
    for gentle in (True, False):
        for frame in f.filters.survey(gentle):
            g, *w = map(float, frame.normal)
            b = np.linalg.norm(w)
            u = np.array([[0.2, -0.4, 0.7]])
            out, h = f.transform(u, frame)
            tangent = np.eye(3) + np.outer(w, w) / (1 + g) - np.outer(out[0], w)
            assert abs(np.linalg.det(tangent / h[0]) - h[0] ** -4) < 1e-13
            for r in f.R:
                # Integrate the candidate density in output coordinates,
                # independently of the ellipsoid change of variables.
                for n, target in enumerate(f.theory(g, r)):

                    def integrand(z, n=n, g=g, b=b, r=r):
                        slope = g - b * z
                        density = (slope**-4, slope**-5 / g, 1)[n]
                        return 0.75 * (r * r - z * z) * density

                    assert abs(quad(integrand, -r, r)[0] - target) < 1e-11
