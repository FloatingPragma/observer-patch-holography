"""Independent checks of the depth, admission, two rates and a broken higher mode."""

import json
from fractions import Fraction as F
from math import pi, sqrt

import numpy as np

from . import rates as r


def test_receipt():
    data = r.run()
    assert r.k.stable(data) == json.loads(r.OUT.read_text())
    ac = data["ac"]
    assert ac["move_interval"][0] < data["link"]["retention"] < ac["move_interval"][1]
    assert (
        abs(ac["rate"]["b3"] - ac["thinned"]["b3"])
        < ac["rate"]["error"] + ac["thinned"]["error"]
    )
    assert abs(ac["rate"]["b3"] - ac["ideal_rows"][0][0]) < ac["rate"]["error"]
    assert (
        abs(ac["b5_held"] - (1 - 2 * ac["move"] * (1 - ac["ideal_rows"][1][1])))
        < ac["error_held"]
    )
    panel = data["angular"]["panel_256"]
    assert panel["29"]["g3_relative_residual"] > 0.05
    assert panel["29"]["clock_cosine"] < 0.7 < panel["4"]["clock_cosine"]
    for name in ("plus", "minus"):
        a = data["angular"]["settings"][name]
        assert abs(ac["b5_held"] + a["means"][1]) < ac["error_held"] + a["error"][1]
        assert abs(ac["b5_held"] - a["means"][2]) > 0.25
        assert (
            abs(a["means"][3] * 4 - data["angular"]["settings"]["centre"]["means"][0])
            < 0.003
        )
        assert abs(a["means"][0]) < a["error"][0]


def ladder(n):
    angle = pi * np.arange(1, n) / n
    v = np.sin(angle)
    p = np.eye(n - 1) * 2
    p += np.eye(n - 1, k=1) + np.eye(n - 1, k=-1)
    q = p * v[None, :] / (p @ v)[:, None]
    prob = v**2 / (v @ v)
    return q, prob, np.cos(angle)


def test_two_rates_and_flux():
    for n in (4, 6, 12, 24, 48, 96):
        d = r.two_rates(n)
        q, prob, z = ladder(n)
        a, b = d["angular_move"], d["radial_move"]
        p = d["first"]
        x, y = d["orders"]
        for ell, f in [(3, z), (5, 4 * z * z - 1)]:
            shift = a * (
                p * (1 - r.harmonic(x, ell)) + (1 - p) * (1 - r.harmonic(y, ell))
            )
            r.k.close(b * (f - q @ f), float(shift) * f)
        chi = pi * np.arange(1, n) / (2 * n)
        potential = -2 * np.cos(2 * chi) / np.sin(2 * chi)
        edge = prob[:-1] * q.diagonal(1) * b * np.diff(potential)
        r.k.close(edge, b * 4 * r.radial(n)["c_flux"] / r.a_price())
        if n == 4:
            r.k.close(edge, float(1 - r.harmonic(29, 3)) / 2)
            high = 16 * z**4 - 12 * z * z + 1
            r.k.close(high, 1 - 4 * z * z)
            assert r.harmonic(29, 9) != r.harmonic(29, 5)
    for m in range(3, 100):
        ratio = (1 - r.harmonic(m, 5)) / (1 - r.harmonic(m, 3))
        assert ratio == F(8 * (m * m + 3 * m + 17), 3 * (m + 6) * (m + 7))
        assert (ratio == 2) == (m == 29)


def test_sphere_cubature():
    # Integrate the folded kernel itself at all three radial nodes and
    # at the centre, using products exact through degree m+9.
    k = 40
    c = np.arange(1, k // 2 + 1) * pi / (k + 1)
    z, w = np.polynomial.legendre.leggauss(k // 2)
    phi = np.arange(2 * k) * pi / k
    c, z, phi = np.meshgrid(c, z, phi, indexing="ij")
    weight = (2 * np.sin(c) ** 2 / (k + 1)) * np.cos(c) * w[None, :, None] / (4 * k)
    radius = np.sin(c)
    x = radius * np.sqrt(1 - z * z)
    u = np.c_[
        (x * np.cos(phi)).ravel(), (x * np.sin(phi)).ravel(), (radius * z).ravel()
    ]
    starts = np.array([[np.sin(j * pi / 8) / sqrt(2)] * 2 + [0.0] for j in range(4)])
    gate = (
        r.k.gate(starts @ u.T, np.outer(r.k.clock(starts), np.cos(c).ravel()), r.M)
        * weight.ravel()
    )
    f = (gate @ r.probes(u)) / gate.sum(axis=1)[:, None]
    target = r.probes(starts) * [float(r.harmonic(r.M, i)) for i in (3, 5, 9, 3)]
    r.k.close(f, target, 1e-12)


def test_signed_recovery():
    q, prob, z = ladder(4)
    p = r.bridge()["retention"]
    q = (1 - p) * np.eye(3) + p * q
    source = np.array([0.5, -0.5, 0.0])
    visits = np.linalg.solve(np.eye(3) - q + prob, source / prob)
    gain = r.bridge()["response_gain_mode"]
    r.k.close((visits * gain * prob) @ z, (source @ z) / (3 * r.a_price()))
    r.k.close(-np.diff(visits * r.bridge()["response_gain_flux"]) / 2, [0.5, 0.0])
