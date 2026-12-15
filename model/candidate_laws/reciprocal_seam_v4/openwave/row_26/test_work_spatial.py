"""Spatial wave Wronskian, independent coherence and both reflecting walls."""

import numpy as np
import pytest

from . import mechanical_wall as wall, six_radii as s, stress_balance
from .test_pair_flux import herm, outer, sides


def spatial(u, v, parity):
    # v is the next unrotated marker. Eliminate all square roots in the Wronskian.
    def gradient(x):
        p = np.pad(x, ((1, 1), (0, 0)), mode="edge")
        return (p[2:] - p[:-2]) / 2

    w = gradient(u)
    moment = herm((1 - 1j) * outer(u, gradient(v)) - (1 + 1j) * outer(v, w))
    z = np.pad(u, ((1, 1), (0, 0)), mode="edge")
    reflected = np.pad(w, ((1, 1), (0, 0)), mode="edge")
    reflected[[0, -1]] *= -1
    pressure = herm(outer(z[1:], reflected[:-1]) - outer(z[:-1], reflected[1:]))
    skip = herm(-1j * outer(z[:-2], z[2:]))
    diff = np.diff(z, axis=0)
    odd = outer(diff, diff) / 2
    # On a wall the continued matching uses an active face iff the end waits.
    active = np.arange(-1, len(u)) % 2 == parity
    change = odd + pressure
    change[active] = -odd[active]
    return moment, pressure, skip, change


def skip_flux(delta, parity):
    # Zero on an active face. The boundary term is fixed by the remaining endpoint.
    flux = np.zeros((len(delta) + 1, *delta.shape[1:]), complex)
    for i in range(parity, len(delta), 2):
        flux[i] = delta[i]
    if (len(delta) - 1) % 2 != parity:
        flux[-1] = -delta[-1]
    return flux


@pytest.mark.parametrize("n", [2, 3, 4, 5, 6, 13])
@pytest.mark.parametrize("h", [0, 1])
def test_both_walls_and_all_marker_inputs(n, h):
    u = np.eye(n)
    v, q, _ = sides(n, h)
    other, _, _ = sides(n, 1 - h)
    moment, pressure, skip, change = spatial(u, v, h)
    later, force, after, shift = spatial(v, other @ v, 1 - h)
    previous = spatial(other.conj().T, u, 1 - h)[0]
    odd = np.diff(u, axis=0)
    m, _, k, _ = stress_balance.step(q, outer(odd, odd) / 2, h)
    flux = skip_flux(after - skip, h)
    for defect in (
        moment - previous + np.diff(pressure, axis=0),
        later - moment + np.diff(force, axis=0),
        after - skip + np.diff(flux, axis=0),
        moment - m - skip + np.diff(change, axis=0),
        force - k - (shift - change) - flux,
    ):
        assert not defect.any()


def test_stationary_flux_and_walls():
    for _, rho in s.launches():
        mean = []
        for h, u in [(1, s.A), (0, s.B)]:
            moment, pressure, _, _ = spatial(s.EYE, u, h)
            q, _, stress, _, _ = s.scores(rho, h)
            m, _, k, _ = stress_balance.step(
                q, np.trace(s.P @ rho, axis1=1, axis2=2), h
            )
            mean.append((k, stress, m))
            np.testing.assert_allclose(
                np.trace(moment @ rho, axis1=1, axis2=2), 0, atol=1e-14
            )
            wave = np.trace(pressure @ rho, axis1=1, axis2=2)
        k, stress, m = [(a + b) / 2 for a, b in zip(*mean, strict=True)]
        np.testing.assert_allclose(wave, k, atol=1e-14)
        np.testing.assert_allclose((wave[1:] + wave[:-1]) / 2, stress, atol=1e-14)
        np.testing.assert_allclose(m, 0, atol=1e-14)


def test_signed_launch_291_and_481():
    # The actual colour comparison acts on 291 (X) and 481 (Y).
    for sign in (-1, 1):
        z = np.zeros((729, 1), complex)
        z[[81, 9], 0] = [1, 1j * sign]
        z /= np.sqrt(2)
        w = z.reshape((3,) * 6)
        answer = 0
        for x in (-1, 1):
            for y in (-1, 1):
                project = (
                    w[:, 0, :, 0]
                    + x * w[:, 1, :, 0]
                    - 1j * y * (w[:, 0, :, 1] + x * w[:, 1, :, 1])
                )
                answer += x * y * np.linalg.norm(project) ** 2 / 4
        assert abs(answer - sign) < 1e-13

        def odd(state):
            return 1 - 2 * wall.SAME @ wall.terminal(state)

        edge = odd(z)
        q = [2 * edge[0]]
        for j in range(1, 5):
            a = j if j % 2 else j - 1
            q.append(edge[a] + 2 * odd(wall.turn(z, (a,)))[2 * j - 1 - a])
        total = sum(np.array(q + [2 * edge[-1]]) * np.array([1, -1] * 3))
        moment = spatial(s.EYE, s.A, 1)[0]
        vector = z[3 ** np.arange(5, -1, -1), 0]
        wave = np.vdot(vector, moment.sum(0) @ vector)
        np.testing.assert_allclose(
            [wave, total], [1, 1 - answer / 2], atol=1e-13, rtol=0
        )
