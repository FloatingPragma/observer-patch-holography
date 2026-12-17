"""Independent checks of the signed reconstruction and the boundary control."""

import json
from fractions import Fraction as F
from math import gamma, pi, sqrt

import numpy as np

from . import sky_signal as sky
from .test_motion import same, saved


def unblur(p):
    """A different inverse. Shift the recurrence one step at a time."""
    # p_j is the response to the j-th power of B. cos θ = 2B-1.
    v = np.asarray(list(map(F, p)), dtype=object)
    u = None
    h = [v[0]]
    while len(v) > 1:
        nxt = 2 * v[1:] - v[:-1]
        if u is not None:
            nxt = 2 * nxt - u[: len(nxt)]
        u, v = v, nxt
        h.append(v[0])
    q = [F(0), -h[0] / 18]
    for x in h[1:]:
        q.append(2 * q[-1] - q[-2] - x / 9)
    e = [F(0)]
    for x in q[1:]:
        e.append(2 * x - e[-1])
    return e[1:]


def test_both_signs_and_reserved_ports():
    out = saved("sky_signal")
    same(json.loads(json.dumps(sky.make())), out)
    controls = saved("sky_signal_arms")
    for case, t in zip(out["results"], controls["cases"], strict=True):
        for k, values in case["fixed_boundary"].items():
            left, right = k.split("/")
            received = unblur(values)
            for label, sign in (("original", 1), ("opposite", -1), ("blank", 0)):
                assert [sign * f for f in received] == list(
                    map(F, t[label][left][right])
                )
            if int(right) in case["receiver"]:
                # The two other reports answer the question at the reserved port.
                sides = [p for p in t["original"][left] if p != right]
                rows = [list(map(F, t["original"][left][i])) for i in sides]
                assert [-x - y for x, y in zip(*rows, strict=True)] == received
    pulse = out["results"][1]
    central = pulse["fixed_boundary"]["1358954730/1358954733"]
    assert central[:3] == ["0", "-1/12", "-5/36"]
    assert pulse["regular_continuation"]["early_central"][:3] == [
        "0",
        "-1/12",
        "-59/432",
    ]
    quiet = out["results"][2]
    assert quiet["fixed_boundary"]["1358956429/1358956431"] == ["0"] * 12
    assert quiet["fixed_boundary"]["1358956429/1358956421"][1] == "29/12"
    assert quiet["regular_continuation"]["early_central"][2] == "1/432"


def test_exact_first_regular_filter():
    # Integer walk in a square with no wrap, before the kernel is sampled.
    q = np.zeros((51, 51), object)
    q[25, 25] = 1
    for _ in range(24):
        q = 30 * q + sum(np.roll(q, k, axis=(0, 1)) for k in sky.RAYS)
    assert sum(q.ravel()) == 36**24
    for (i, j), x in sky.kernel(1).items():
        assert abs(x - q[25 + i, 25 + j] / 36**24) < 1e-14
    for case in saved("sky_signal")["results"]:
        z = case["regular_continuation"]
        if case["label"] == "strict_zero":
            assert all(r["central"] == 0 for r in z["widths"])
            continue
        r = z["widths"][-1]
        assert r["R"] == 32 and r["frame_difference"] < 4.34e-6
        assert r["scaled_error"] < 5.5e-5
        assert abs(np.linalg.norm(z["scaled_limit"]) - 0.0193171038244) < 2e-12


def test_current_noise_and_parity():
    # Vacuum angular integration for the two odd filters. Both are real
    # measurements, with conjugate weights at opposite momenta.
    theta = np.arange(256) * 2 * pi / 256
    e = np.stack([np.ones_like(theta) / sqrt(2), np.cos(2 * theta)])
    odd = 1j * np.stack([np.cos(theta), np.sin(theta)])
    assert np.max(abs(np.roll(odd, 128, axis=1) - odd.conj())) < 2e-15
    assert np.max(abs(odd @ odd.conj().T / 128 - np.eye(2))) < 2e-15
    dipole = 2j * np.sin(0.25 * np.cos(theta))
    assert np.max(abs(e @ dipole)) < 2e-13 and abs((odd @ dipole)[0]) > 60
    # A separate radial integral of (d(-Delta) exp(Delta) phi)^2.
    k = np.linspace(0, 10, 4097)
    noise = np.trapezoid(k**6 * np.exp(-2 * k * k), x=k) / (8 * pi)
    assert abs(noise - gamma(3.5) / (16 * pi * 2**3.5)) < 1e-12
