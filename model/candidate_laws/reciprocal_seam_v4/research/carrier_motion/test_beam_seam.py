"""Direct shears, simultaneous blind inputs and an independent ordered path integral."""

import json
from copy import deepcopy
from itertools import pairwise, product
from math import pi

import numpy as np
import pytest
from scipy.special import j0, j1

from . import beam_seam as b

RAW = json.loads(b.SOURCE.read_bytes())
TOURS = json.loads(b.old.base.INPUT.read_bytes())["tours"]


def test_clock_controls_and_coefficients():
    report = b.make()
    assert report["shortest_laps"] == 5 and report["shortest_up_to_sign"] == 2
    for panel in report["panels"]:
        ans = panel["comparison"]
        assert ans["twin"]["admitted_triples"] == [[2, 6, 3]]
        assert ans["active"]["admitted_triples"] == [[3, 3, 4]]
        assert ans["active"]["admitted_603_882_1026_474"] == [[3, 3, 4, 2]]
        a = np.array(ans["active"]["third"])
        t = np.array(ans["twin"]["third"])
        assert max(abs(a[:2] - t[:2])) < 2 * b.U < abs(a[2] - t[2])
    copy = deepcopy(RAW["panels"][0])
    rows = copy["samples"]["active"]
    rows[0]["clock"] = rows[1]["clock"]
    with pytest.raises(ValueError, match="clock"):
        b.decode(copy, RAW["trials"], np.zeros(3))


def test_independent_shears():
    V, C, axes, a, _ = b.geometry(TOURS)
    for triple in ([3, 3, 4], [1, 3, 4], [3, 1, 4], [6, 2, 6], [2, 6, 3], [8, 10, 9]):
        a[b.EXTERIOR] = triple
        a[473] = 5
        a[474] = 7
        e = V @ b.Q.T * 1.0
        p = np.zeros((C.shape[1], 3))
        early = []
        for _ in range(3):
            early.append(axes.T @ e)
            p -= C.T @ e / 3
            e += C @ (p / a[:, None]) / 3
        components = np.array(early)
        # Every matching can also be empty. Check all 4^3 schedules.
        for order in product(range(4), repeat=3):
            for i, k in enumerate(order):
                if k != 3:
                    assert max(abs(components[i, k])) < 1e-14
        x, y, z = 1 / np.array(triple)
        np.testing.assert_allclose(
            729 * (axes[:, -1] @ e),
            [x + y - 2, y + 2 * z - 3, z + 1 / 7 - 2],
            atol=1e-12,
            rtol=0,
        )


def paths(xmean, ymean, v, c, u, beta, t):
    """Coherent sum over residence times with the Weyl product phase."""
    g = pi / 4
    h = 1 / 108
    x, w = np.polynomial.legendre.leggauss(16)
    x = (1 + x) / 2
    w = w * np.exp(-1j * g) / 2
    arg = g * np.sqrt(x * (1 - x))
    stay = np.r_[np.exp(-1j * g), -w * g * g * (1 - x) * j1(2 * arg) / arg]
    move = np.r_[0, 1j * g * w * j0(2 * arg)]
    q = 2 * h * np.r_[0, x]
    difference = q[None, :] - q[:, None]
    phase = (xmean - 0.5) * difference + t * (ymean + beta * (q[None, :] + q[:, None]))
    var = v * difference**2 + 2 * t * c * difference + u * t * t
    mat = np.exp(1j * phase - 0.5 * var)
    return stay.conj() @ mat @ stay + np.exp(-1j * t) * (move.conj() @ mat @ move)


def test_residence_integral():
    V, C, axes, a, boundary = b.geometry(TOURS)
    d = axes[:, -1]
    x = np.zeros(len(d))
    field = json.loads(b.CHART.read_bytes())["support"]["field"]
    ed = {(i, j): k for k, (i, _, j, *_) in enumerate(field)}
    for i, j in pairwise(RAW["delivery"]):
        if (i, j) in ed:
            x[ed[i, j]] -= 1
        else:
            x[ed[j, i]] += 1
    # Backwards recurrence for initial electric and magnetic coefficients.
    prev = d.copy()
    z = d.copy()
    w = np.zeros(C.shape[1])
    coeff = []
    for _ in range(4):
        assert np.max(abs(z[boundary])) < 1e-14
        coeff.append((z, C.T @ z, w))
        w = w + (C.T @ z) / a / 3
        prev, z = z, 2 * z - prev - C @ ((C.T @ z) / a) / 9
    X, m, p = coeff[2]
    Y, n, q = coeff[3]
    v = 9 * (m @ m + p @ p)
    u = 9 * (n @ n + q @ q)
    c = 9 * (m @ n + p @ q)
    beta = 9 * (m @ q - p @ n)
    np.testing.assert_allclose(beta, 6, atol=1e-12)
    for h, panel in enumerate(RAW["panels"]):
        theta = (0.125, -0.109375)[h]
        series = b.ordered(panel["samples"]["active"], panel["calibration"])
        for i, reading in enumerate(series[-1]["signs"]):
            source = x if i == 0 else x + (-1) ** (i + 1) * V @ b.Q[(i - 1) // 2]
            expected = paths(X @ source, Y @ source, v, c, u, beta, theta)
            measured = b.old.base.field(reading)
            assert abs(measured - expected) < 8e-7
            np.testing.assert_allclose(
                paths(X @ source, Y @ source, v, c, u, beta, 0), 1, atol=1e-13
            )
