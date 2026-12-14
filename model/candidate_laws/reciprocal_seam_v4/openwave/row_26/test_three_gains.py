"""Check the response volumes directly and the finite inequality algebraically."""

from fractions import Fraction as F
import json
from math import log

import numpy as np
from sympy import simplify, symbols

from . import three_gains as m
from .history_check import compare
from .test_contact_clock import native, observed


def test_exact_family_and_gap():
    a = symbols("a", positive=True)
    u, t, r = m.fractions(a)
    o, i = (r + t) / 3, (r + 2 * t) / 3
    assert simplify((1 + 3 * o) / 2 - 1 / a**2) == 0
    assert simplify((2 + 3 * (o + i)) / 4 - a) == 0
    x = a - 1
    k = (a + 1) / a**2
    bound = ((o - F(1, 3)) ** 2 + (i - F(1, 3)) ** 2) / 8
    reward = (2 * x + 1 / a**2 - 1) / 6
    # Pinsker minus the positive reward with ln(2) replaced by 1.
    surplus = bound - reward - x**2 * F(7, 36)
    assert simplify(surplus - x**2 * ((k - F(1, 2)) ** 2 / 9 + 1 / (6 * a**2))) == 0
    for p in [F(1001, 1000), F(101, 100), F(21, 20)]:
        assert min(m.fractions(p)) > 0


def test_receipt_and_controls():
    data = m.read()
    compare(
        data,
        json.loads(m.OUT.read_bytes()),
        (
            "blank_tag",
            "gains",
            "area",
            "volume",
            "reciprocal_area",
            "entropy",
            "linear",
            "residual",
        ),
    )
    for name, arm in data["trials"].items():
        scale = data["unit"]
        forward, reverse = np.asarray(arm["gains"]) / scale
        a, same, b = forward
        assert a == same
        assert np.array_equal(reverse, forward[::-1])
        assert abs(arm["linear"] / scale - log(2) / 3 * (a - 1)) < 1e-10
        if "/" in name:
            assert arm["volume"] == scale
            assert a == float(F(name))
            assert arm["area"] / scale == b < 1 < arm["reciprocal_area"] / scale == a
            assert arm["residual"] / scale < -((a - 1) ** 2) * 7 / 36
    assert data["trials"]["1001/1000"]["entropy"] > 0
    assert data["trials"]["101/100"]["entropy"] < 0
    assert data["trials"]["high"]["volume"] < data["unit"]


def test_held_all_native_routes():
    """No use of the two-site formula. Replace one input on the full guide."""
    rho = m.prepare()[0]["21/20"]
    gates = native()
    article = json.loads(m.OUT.read_bytes())
    arm = article["trials"]["21/20"]
    assert np.linalg.eigvalsh(rho).min() > 0
    sweep = gates[1] @ gates[0]
    assert abs(sweep @ rho @ sweep.conj().T - rho).max() < 1e-13
    frames = list(m.frames())
    for frame in frames:
        raw = observed(frame @ rho @ frame.conj().T, gates[0])
        assert abs(m.c.split(raw) - m.contact(rho, frame)).max() < 1e-13

    grid = np.arange(243).reshape((3,) * 5)
    for age in range(2):
        u = gates[1 - age] @ gates[age]
        for route in range(3):
            sender = route + 2 * ((age + route) % 2)
            receiver = 2 * route + 2 - sender
            i, j = [np.moveaxis(grid, k, 0).reshape(3, 81) for k in (sender, receiver)]
            rest = sum(rho[np.ix_(idx, idx)] for idx in i)
            prob = np.zeros(2)
            for x in m.f.v.settings():
                for branch, tag in enumerate([m.f.v.MIXED, x]):
                    prepared = np.zeros_like(rho)
                    prepared[np.ix_(i.ravel(), i.ravel())] = np.kron(tag, rest)
                    final = u @ prepared @ u.conj().T
                    reduced = np.einsum(
                        "iaja->ij", final[j[:, :, None, None], j[None, None, :, :]]
                    )
                    prob[branch] += np.vdot(x, reduced).real / 12
            expected = np.array(arm["blank_tag"][age][route]) / article["unit"]
            np.testing.assert_allclose(prob, expected, rtol=0, atol=6e-11)
        rho = gates[0] @ rho @ gates[0].conj().T


def test_spatial_derivative_and_resolution():
    # h = f(r) I on the unit ball. Include arbitrary constant strain and
    # boundary motion, with angular integrals divided by 4 pi.
    from sympy import diff, integrate

    r, shift, constant = symbols("r shift constant")
    f = constant - 5 * r**2
    scalar = -2 * (diff(f, r, 2) + 2 * diff(f, r) / r)
    area = f.subs(r, 1) + 2 * shift
    volume = 3 * integrate(3 * f * r**2 / 2, (r, 0, 1)) + 3 * shift
    weighted = integrate(scalar * (1 - r**2) * r**2 / 2, (r, 0, 1))
    assert simplify(scalar) == 60
    assert simplify(weighted + 2 * (area - 2 * volume / 3)) == 0
    assert area.subs(shift, F(3, 2) - constant / 2) == -2
    assert volume.subs(shift, F(3, 2) - constant / 2) == 0
    assert (1 - F(12, 10000) * F(21, 20) ** 2) ** -3 - 1 < F(41, 10000)
