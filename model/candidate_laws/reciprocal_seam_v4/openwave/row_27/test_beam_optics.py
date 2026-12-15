"""Independent geodesics, two transverse Jacobi vectors and constant-curvature controls."""

from math import sqrt
import json
import numpy as np
import pytest
from scipy.integrate import solve_ivp

from . import beam_optics as b


def test_preparation():
    data = json.loads(b.null_beam.OUT.read_bytes())
    strength, star, rho, frame = b.record(data)
    np.testing.assert_allclose(strength, 1, rtol=0, atol=1e-10)
    for arm in data["arms"]:
        v = arm["speed"]
        points = np.array(arm["tips"])
        t = arm["profiles"][-1]
        assert max(abs(np.diag(t["contrast"]))) < 1e-10
        # Difference-mode reading at the actual flat velocity of the tips.
        power = -t["contrast"][0][1] / (2 * arm["flat_radius"] ** 2)
        assert power == pytest.approx(
            (1 - arm["flat_speed"]) / (1 + arm["flat_speed"]), abs=1e-9
        )
        flat_metric = np.diag([-1, 1, 1, 1])
        dx = points[1] - points[0]
        assert -dx @ flat_metric @ dx == pytest.approx(4 * arm["flat_radius"] ** 2)
        # Independent correction to the local velocity needed at the centre.
        recovered = (
            power
            * (1 + arm["flat_speed"])
            / (1 - arm["flat_speed"])
            * (1 - v)
            / (1 + v)
        )
        idx = b.report()["diamond_speeds"].index(v)
        assert star**4 * recovered / 30 == pytest.approx(
            b.report()["diamond_coefficients"][idx]
        )
    with pytest.raises(ValueError):
        b.panel(0.24, star, rho, frame)


def log_area(length, sign, cos_angle, amplitude, star, orient, weyl):
    # y is flat coordinate displacement divided by A★. Numeric tidal matrix
    # uses the three signed profiles separately, plus a rotating traceless part.
    def ode(y, state):
        screen, speed = state.reshape(2, 2, 2)
        gain = star * (1 + orient * y)
        rate = (gain / star) ** 2
        phase = star * y * (orient - cos_angle)
        grads = np.array([1, -phase, phase]) * star * (orient - cos_angle) * rate
        convergence = gain**2 * np.dot(b.null_beam.SIGN, grads**2)
        x, z = np.cos(13 * y), np.sin(13 * y)
        tidal = convergence * np.eye(2) / 2 + weyl * np.array([[x, z], [z, -x]])
        return np.array([speed, -sign * amplitude * tidal @ screen]).ravel() / rate

    initial = np.r_[np.zeros(4), np.eye(2).ravel()]
    result = solve_ivp(
        ode,
        (0, length / (1 - orient * length)),
        initial,
        method="DOP853",
        atol=2e-15,
        rtol=1e-13,
    )
    assert result.success
    j = result.y[:4, -1].reshape(2, 2)
    assert np.linalg.det(j) > 0
    return np.linalg.slogdet(j / length)[1]


def test_raw_screen_area():
    record = b.report()
    amp = 0.005
    for row in record["pencils"]:
        for angle, name, orient in (
            (1, "co", 1),
            (0, "transverse", 1),
            (-1, "counter", 1),
            (1, "counter_reversed_A", -1),
        ):
            for weyl in (0, 0.2):
                logs = [
                    log_area(
                        row["affine_length"],
                        sign,
                        angle,
                        amp,
                        record["A_star"],
                        orient,
                        weyl,
                    )
                    for sign in (1, -1)
                ]
                assert (logs[0] - logs[1]) / (2 * amp) == pytest.approx(
                    row[name], abs=1e-10
                )


def test_common_metric_and_frozen_control():
    record = b.report()
    saved = json.loads(b.OUT.read_bytes())
    assert record.keys() == saved.keys()
    for key, value in saved.items():
        if key == "pencils":
            for first, last in zip(value, record[key], strict=True):
                assert first == pytest.approx(last, rel=1e-9)
        elif isinstance(value, (str, type(None))):
            assert record[key] == value
        else:
            np.testing.assert_allclose(record[key], value, rtol=1e-9, atol=1e-12)
    v = b.SPEED
    c = record["diamond_difference"]
    assert record["optical_difference"] == pytest.approx(record["transfer"] * c)
    first, last = record["pencils"]
    other = first["counter_frozen_density"] - last["counter_frozen_density"]
    assert other == pytest.approx(record["frozen_transfer"] * c)
    assert record["optical_difference"] > other * 1.59
    # Local co/counter contrast is kinematic for any symmetric Ricci response.
    g = 1 / sqrt(1 - v * v)
    for rr in [np.array([[3, 1], [1, 0]]), np.array([[1, -1], [-1, 1]])]:

        def delta(w):
            return np.array([1, -w]) @ rr @ [1, -w] - np.array([1, w]) @ rr @ [1, w]

        assert delta(1) / 6 == pytest.approx(16 / 3 * g**2 * delta(v) / 30)
