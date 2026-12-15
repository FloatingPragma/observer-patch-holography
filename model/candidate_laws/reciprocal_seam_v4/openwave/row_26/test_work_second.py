"""Two-site spatial difference on a doubled path and its exact wall correction."""

import numpy as np
import pytest

from . import mechanical_wall as wall, six_radii as s, stress_balance
from .test_pair_flux import herm, outer, sides
from .test_work_spatial import skip_flux, spatial


def lifted(u):
    return np.concatenate([u, u[::-1]])


def shift(x, d):
    return np.roll(x, -d, axis=0)


def second(x):
    return (shift(x, 2) - shift(x, -2)) / 4


def wave(u, v, h):
    n = len(u)
    z, later = lifted(u), lifted(v)
    w, after = second(z), second(later)
    moment = herm((1 - 1j) * outer(z, after) - (1 + 1j) * outer(later, w))
    pressure = herm(outer(z, shift(w, -1)) - outer(shift(z, -1), w))
    skip = herm(-1j * outer(shift(z, -1), shift(z, 1)))
    active = (np.arange(2 * n) - 1) % 2 == h
    boundary = (shift(skip, -1) - skip) / 2
    boundary[active] += pressure[active]
    np.testing.assert_array_equal(skip[n:], -skip[:n][::-1])
    np.testing.assert_array_equal(w[n:], -w[:n][::-1])
    return moment[:n], pressure[: n + 1], skip[:n], boundary[: n + 1]


@pytest.mark.parametrize("n", [2, 3, 4, 5, 6, 13])
@pytest.mark.parametrize("h", [0, 1])
def test_doubled_path(n, h):
    u = np.eye(n)
    v, q, _ = sides(n, h)
    other, _, _ = sides(n, 1 - h)
    # Reflection, including the two outer contacts, gives the exact finite turn.
    x = np.arange(2 * n)
    perm = (x + np.where(x % 2 == h, 1, -1)) % (2 * n)
    np.testing.assert_array_equal(
        second(np.eye(2 * n)[perm]), second(np.eye(2 * n))[perm]
    )
    np.testing.assert_array_equal(
        (lifted(u) + 1j * lifted(u)[perm]) / (1 + 1j), lifted(v)
    )

    m2, p2, skip, h2 = wave(u, v, h)
    m3, p3, later, h3 = wave(v, other @ v, 1 - h)
    prior = wave(other.conj().T, u, 1 - h)[0]
    c = skip_flux(later - skip, h)
    m1, _, _, h1 = spatial(u, v, h)
    _, p1next, _, h1next = spatial(v, other @ v, 1 - h)
    odd = np.diff(u, axis=0)
    m, _, k, _ = stress_balance.step(q, outer(odd, odd) / 2, h)
    for residual in (
        m2 - prior + np.diff(p2, axis=0),
        m3 - m2 + np.diff(p3, axis=0),
        m2 - skip + np.diff(h2, axis=0),
        p3 - c - h3 + h2,
        m1 - m2 - m + np.diff(h1 - h2, axis=0),
        p1next - p3 - k - (h1next - h3) + (h1 - h2),
    ):
        assert not residual.any()


def test_static_arms_and_moving_signs():
    for h, u in ((0, s.B), (1, s.A)):
        m2, p2, _, h2 = wave(s.EYE, u, h)
        for _, rho in s.launches():
            for x in (m2, p2, h2):
                np.testing.assert_allclose(
                    np.trace(x @ rho, axis1=1, axis2=2), 0, rtol=0, atol=1e-14
                )
    m1 = spatial(s.EYE, s.A, 1)[0]
    for sign in (-1, 1):
        v = s.EYE[1] + sign * 1j * s.EYE[3]
        assert np.vdot(v, (m1 - m2).sum(0) @ v) / 2 == 1 - sign / 2


def test_wall_comparison():
    # Marker at 288 minus marker at 290. The A visit leaves the left end waiting.
    z = np.zeros((729, 1), complex)
    z[[243, 27], 0] = [1, -1]
    z /= np.sqrt(2)

    def xy(state, j, phase):
        a = state.reshape((3,) * 6)
        b = np.moveaxis(a, j, 1)
        return sum(
            x
            * y
            * np.linalg.norm(
                b[0, 0] + x * b[1, 0] + phase * y * (b[0, 1] + x * b[1, 1])
            )
            ** 2
            / 4
            for x in (-1, 1)
            for y in (-1, 1)
        )

    p = (xy(z, 1, 1) - xy(z, 2, 1)) / 4
    v = wall.turn(z, wall.A)
    after = (xy(v, 1, 1) - xy(v, 2, 1)) / 4
    change = (xy(v, 1, -1j) - xy(z, 1, -1j)) / 2
    np.testing.assert_allclose([p, after, change], [0.25, 0, -0.25], rtol=0, atol=1e-14)
