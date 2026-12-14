"""Independent checks from the lapse and the observed angular integrand."""

import json
from math import exp, log, sqrt

from . import weak_exterior_release as a


def test_replay():
    data = a.run()
    assert data == json.loads(a.OUT.read_bytes())
    assert data["constant_moment_interval"] == [99600000, 100400000]
    control = data["signed_control"]
    assert control["total_variation"] / a.UNIT < 1.6e-5
    assert control["rj_reference"] > 0 > control["rj_control"]
    assert control["azimuth"] == a.survey.panel(0, 0)["angle"]
    for key in ("constant", "angular_tail"):
        assert control[key]["moment"] == 0
        assert control[key]["average"] == a.UNIT // 100


def test_direct_release():
    s = a.survey

    # Derive the release from a local gradient of A, independently of D'.
    def lapse(x):
        return sqrt(s.f(x)) * exp(a.shape(x)[0])

    dx = 1e-7
    for t in (-1.2, -0.85, -0.43, 0, 0.39, 0.91, 1.2):
        x = a.CENTRE + t * a.WIDTH
        rj = s.f(x) * (lapse(x + dx) - lapse(x - dx)) / (2 * dx * lapse(x))
        assert abs(rj - a.release(x)) < 2e-9
    assert (
        abs(a.integral(lambda x: a.release(x) / s.f(x)) - log(lapse(2) / lapse(1)))
        < 1e-13
    )
    assert abs(a.integral(lambda x: s.weight(x) * a.shape(x)[0])) < 1e-15


def test_nonzero_moments():
    # Check both signs against a direct probability-weighted release survey.
    s = a.survey
    for b in (0.001, -0.002):

        def rj(x):
            return s.H / (2 * x * x) + s.f(x) * 2 * b * (x - 1)

        def tail(x):
            return s.integral(s.weight, x)

        for w, moment in (
            (lambda x: 1, b),
            (tail, b * s.integral(lambda x: s.weight(x) * (x - 1) ** 2)),
        ):
            norm = s.integral(lambda x: w(x) / (x * x * s.f(x)))
            average = s.integral(lambda x: 2 * w(x) * rj(x) / s.f(x)) / norm
            assert abs(average - (s.H + 2 * moment / norm)) < 1e-13
