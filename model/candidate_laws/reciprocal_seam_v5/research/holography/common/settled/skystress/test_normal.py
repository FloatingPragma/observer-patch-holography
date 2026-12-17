import json
from math import exp, log, pi, sqrt

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skystress import (
    normal as n,
)
from scipy.integrate import quad


def test_replay():
    assert json.loads(n.render()) == json.loads((n.HERE / "readings.json").read_text())


def test_sky_intervals():
    for R in (0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 0.95, 0.999):
        val = quad(lambda r, R=R: 3 * r * r * n.kernel(r, R), 0, R, epsabs=1e-13)[0]
        assert abs(val - n.phi(R)) < 1e-11
        assert 0 < n.phi(R) < 1


def test_phase_filter():
    for code in ([0], [1], [0, 1], [1, 3]):
        m, _ = n.filter_bank(code)
        target = np.diag([1j if i in code else 1 for i in range(4)])
        ref = (set(range(4)) - set(code)).pop()
        assert np.max(abs(m[:4, :4] / m[ref, ref] - target)) < 1e-12
    for d in n.compare():
        assert sum(d["visits"]) == 244


def test_changing_the_reference():
    def radius(p):
        return sqrt(2 * (1 - p))

    def beta(p):
        return log(2 * (1 - p) / p)

    def rho(p, shift, dynamic):
        a = radius(p)
        tau = (
            n.K * 2 * pi * a / beta(p)
            if dynamic
            else n.calibration()["single_tau_over_a"]
        )
        return (p - shift) * n.K / tau / (4 * pi * a**3 / 3)

    for shift, mode, goal in [
        (0.5, False, 1),
        (0.5, True, 1),
        (0, False, 2.5),
        (0, True, 3 - 2 / log(2)),
    ]:
        h = 1e-6
        val = (rho(0.5 + h, shift, mode) - rho(0.5 - h, shift, mode)) / (2 * h)
        assert abs(val / n.calibration()["a4_density_slope"] - goal) < 1e-8
    assert abs(exp(-beta(0.5)) - 0.5) < 1e-14
    G = 2 * pi / log(2)
    assert abs(8 * pi * G * rho(0.5, 0, False) - 3) < 1e-13
