"""Independent convolution and continuum filter checks for the bounded angular test."""

import json

import numpy as np
from scipy.integrate import quad
from scipy.special import j0

from . import angular_bound as a
from .test_motion import same, saved


def test_receipt():
    r = a.make()
    same(json.loads(json.dumps(r)), saved("angular_bound"))
    assert [x["below_minus_two_fifteenths"] for x in r["sweep"]] == [12, 12, 0]
    assert [x["angular_within_045"] for x in r["additional"]] == [
        True,
        False,
        False,
        True,
        True,
        False,
    ]


def test_direct_pair_and_time():
    src, _d, X = a.pulses()
    r = saved("angular_bound")
    assert a.digest(src) == r["input_sha256"]
    p = np.arange(321) / 1000
    k = np.arange(1, 211)
    T = (2 / np.pi) * np.sin(np.outer(p, k)) * np.exp(-(k**2) / (2 * 40**2))
    y = (T @ X.reshape(len(k), -1)).reshape(321, *X.shape[1:])
    z = np.array([(y[: i + 1] * y[i::-1]).sum(0) for i in range(160, 321)])
    for row in r["additional"]:
        j = row["receiver"]
        x = z[:, 2, j] / np.sqrt(z[:, 2, 2] * z[:, j, j])
        assert abs(x.min() - row["most_negative"]) < 1e-12
        t = row["sinc"]["time"]
        arg = p[160:] * t
        assert (
            abs(
                np.max(abs(x - np.sin(arg) / arg * np.exp(-(t**2) / 3200)))
                - row["sinc"]["max_error"]
            )
            < 1e-12
        )
        if j == 6:
            for m, (interval, _) in r["bound"]["intervals_by_direction"].items():
                assert interval[0] < x[int(m) - 160] < interval[1]


def test_intrinsic_taper_and_planar_control():
    # Independently integrate the final Gaussian and angular average.
    k = 0.025
    t = 17.84
    for j in a.GRID:
        p = j * 0.001

        def weight(v, p=p):
            return (
                v
                * (
                    np.exp(-0.5 * ((v - p) / k) ** 2)
                    - np.exp(-0.5 * ((v + p) / k) ** 2)
                )
                / (k * np.sqrt(2 * np.pi) * p)
            )

        val = quad(lambda v: weight(v) * np.sinc(t * v / np.pi), 0, 0.65)[0]
        assert abs(val - np.sinc(t * p / np.pi) * np.exp(-0.5 * (k * t) ** 2)) < 1e-11
        v2 = quad(lambda v: weight(v) * j0(t * v), 0, 0.65)[0]
        h = (
            quad(
                lambda z, p=p: (
                    (
                        np.cos(p * t * np.cos(z))
                        - k * k * t * np.cos(z) * np.sin(p * t * np.cos(z)) / p
                    )
                    * np.exp(-0.5 * (k * t * np.cos(z)) ** 2)
                ),
                0,
                np.pi,
            )[0]
            / np.pi
        )
        assert abs(h - v2) < 1e-11
        # Two planar waves, no normal component assigned.
        b = quad(lambda z, p=p: j0(z * t) * j0((p - z) * t), 0, p)[0] / p
        assert abs(b - np.sinc(t * p / np.pi)) < 1e-12
