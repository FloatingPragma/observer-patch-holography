"""Audit the same-record sharp charge dispersion and its finite window."""

from math import acos, atan2, cos, hypot, pi, sin, sqrt
from pathlib import Path
import json

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import staggered as t
from .guide import compatible

DATA = json.loads(Path(t.__file__).with_name("staggered.json").read_bytes())


def theory(f):
    d = (6*f+9)/108
    g = pi/4
    w = hypot(g, d/2)
    p = (g*sin(w)/w)**2
    beta = 2*d + 2*atan2(d*sin(w)/(2*w), cos(w))
    gap = acos((1-p)*cos(beta)+p)
    return p, beta, gap


def test_the_two_return_inversion_and_every_unused_terminal():
    check(t.read(), DATA)
    assert DATA["origin"] == 40 and DATA["electron_rest_energy"] is None
    for name, row in DATA["panels"].items():
        p, beta, gap = theory(int(name))
        decoded = t.infer(*row["home"][:2], row["order"])
        for key, y in (("crossing", p), ("folded_angle", beta), ("half_gap", gap),
                       ("kinetic_inertia", sin(gap)/p),
                       ("required_square_speed", p*gap/sin(gap))):
            a, b = decoded[key]
            assert a < y < b and b-a < 3e-5
        assert decoded["required_square_speed"][0] > 0.5
        for interval, counts in zip(decoded["predicted_returns"], row["home"][2:], strict=True):
            assert compatible(interval, counts) and interval[1]-interval[0] < 0.0005
        assert compatible(decoded["predicted_left"], row["left"])
        assert row["half_rate_first"] > 0.72
        assert not compatible([0.72, 1], row["home"][0])
        other = DATA["panels"][str(-1-int(name))]
        assert not compatible(decoded["predicted_left"], other["left"])
        for alias in (-beta, pi-beta, pi+beta):
            np.testing.assert_allclose(t.return_curve(p, alias), t.return_curve(p, beta),
                                       atol=1e-13, rtol=0)
            assert abs(t.extended(p, alias, 0, row["order"])[0]
                       - t.extended(p, beta, 0, row["order"])[0]) < 1e-13
        minus, plus = t.boundaries(decoded, row["end_return_2"], row["order"])
        assert compatible(plus["left_end_11"], row["left_end_11"])
        assert not compatible(minus["left_end_11"], row["left_end_11"])
        for i, count in zip(plus["home_13_20"], row["home_13_20"], strict=True):
            assert compatible(i, count) and i[1]-i[0] < 0.003
        assert not compatible(minus["home_13_20"][1], row["home_13_20"][1])
    with pytest.raises(ValueError):
        t.infer(row["home"][0], [1, t.TRIALS-1], row["order"])
    with pytest.raises(ValueError):
        t.infer(row["home"][0], [t.TRIALS//10*9, t.TRIALS-t.TRIALS//10*9], row["order"])


def test_native_sweep_and_independent_transfer_matrix_through_first_end_effect():
    _, links = t.wiring()
    for f in (-1, 0):
        s, x, _ = t.book(links, f)
        p, beta, gap = theory(f)
        step = np.eye(len(x), dtype=complex)
        for group in s.layers:
            step = expm(-1j*s._generator(group)) @ step
        # A phase at the first interior holder plus the mean staggering.
        cost = 6*(s.electric[0]+(6*f+9)/216) + pi/2
        k = 2*pi*np.arange(64)/64
        r = 1j*sqrt(p)
        c = sqrt(1-p)
        even = np.array([[c, r], [r, c]])
        odd = np.array([[[c, r*np.exp(-1j*z)], [r*np.exp(1j*z), c]] for z in k])
        transfer = np.diag(np.exp([1j*beta, -1j*beta])) @ odd @ even
        for n in range(1, 14):
            direct = np.linalg.matrix_power(step, n)[0, 0]*np.exp(1j*cost*n)
            bulk = np.mean(np.linalg.matrix_power(transfer, n)[:, 0, 0])
            if n == 13:
                assert abs(direct-bulk) > 0.0002
            else:
                assert abs(direct-bulk) < 1e-12
        q = (1-p)*cos(beta) + p*np.cos(k)
        assert abs(acos(max(q))-gap) < 1e-14
        assert np.max((p*np.sin(k))**2/(1-q*q)) < p < p*gap/sin(gap)
        # Reversal agrees inside the guide. End contacts break that equivalence.
        reverse, y, _ = t.book(links, -3-f)
        for n in (1, 5, 11, 12):
            left = abs(s.evolve(6*n)[np.argsort(x)])**2
            right = abs(reverse.evolve(6*n)[np.argsort(y)])**2
            assert abs(left[t.START]-right[t.START]) < 1e-13
            if n <= 5:
                np.testing.assert_allclose(left, right, atol=1e-13, rtol=0)
            if n == 11:
                assert abs(left[0]-right[0]) > 0.06
        # The two diagonal costs for an end and an interior site differ by gamma.
        d = (6*f+9)/108
        gamma = pi/4 + 6*d/4 - beta/2
        order = [t.PATH.index(a) for a, _ in s.edges]
        observed = [abs(s.evolve(66)[np.argmin(x)])**2]
        observed.extend(abs(s.evolve(6*n)[0])**2 for n in (13, 20))
        np.testing.assert_allclose(t.extended(p, beta, gamma, order)[1:],
                                   observed, atol=1e-13, rtol=0)
