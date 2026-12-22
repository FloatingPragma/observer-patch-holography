"""Tide's opening weights, exact lattice walk counts and Fourier coefficients."""
from fractions import Fraction
from math import comb, exp, isqrt, pi, sqrt

import numpy as np

from ..unison_dwell.read import receive
from . import law


def walks(steps, offset):
    """Count lazy triangular walks to (offset,0) using integer arithmetic.

    Choose a up and a down steps in the second lattice coordinate. Their
    first-coordinate polynomial is (1+x)^a (1+x^-1)^a. The remaining k
    steps contribute (1+x+x^-1)^k, accumulated by a three-term recurrence.
    """
    total = 0
    row = [1]
    for k in range(steps+1):
        if (steps-k) % 2 == 0:
            a = (steps-k)//2
            ways = 0
            choose = 1
            for b in range(2*a+1):
                i = k + offset + a - b
                if 0 <= i <= 2*k:
                    ways += choose*row[i]
                choose = choose*(2*a-b)//(b+1)
            total += comb(steps, k)*comb(2*a, a)*ways
        pad = [0, 0] + row + [0, 0]
        row = [u+v+w for u, v, w in zip(pad, pad[1:], pad[2:])]
    return total


def exact(j, r):
    # Initial covariance is 1/6 at zero, 1/18 on six neighbours. Thus
    # C_0=(2I+W)/18 for W the unnormalized seven-way walk.
    return Fraction(2*walks(2*j, r) + walks(2*j+1, r), 18*7**(2*j))


def fourier(j, r):
    """Alias-free quadrature. Each coordinate degree is at most 2j+1+r."""
    n = 2*j+2+r
    x = 2*pi*np.arange(n)/n
    y = x[:, None]
    # Sum of squared opening multipliers of the two independent triangle
    # orientations. Each face supplies one random variable at three sites.
    initial = 2*abs(1 + np.exp(1j*x) + np.exp(1j*y))**2 / 36
    walk = (1 + 2*(np.cos(x) + np.cos(y) + np.cos(x-y)))/7
    return float(np.mean(initial * walk**(2*j) * np.cos(r*x)))


def table():
    for j in (0, 4, 16, 64, 256):
        r = isqrt(j)
        yield j, r, float(exact(j, 0)), float(exact(j, r))


def test_counts_and_heat_constant():
    assert exact(0, 0) == Fraction(1, 6)
    assert exact(0, 1) == Fraction(1, 18)
    assert exact(0, 2) == 0
    for j, r, variance, covariance in table():
        np.testing.assert_allclose([variance, covariance], [fourier(j, 0), fourier(j, r)],
                                   rtol=3e-13, atol=1e-17)
    # Triangle basis vectors have unit length and meet at 60 degrees.
    # At separation sqrt(j) the limiting correlation is exp(-7/12).
    constant = 7*sqrt(3)/(48*pi)
    assert abs(j*variance/constant - 1) < .003
    assert abs(j*covariance/(constant*exp(-7/12)) - 1) < .003


def test_opening_and_kernel_against_archive():
    level, seed = law.BOOKINGS[0]
    log, _, _, _ = receive(law.HERE / "records" / f"L{level}-{seed}")
    faces = np.asarray(log["faces"])
    # Verify the generator's seven-symbol draw for this booking separately
    # from the heat reader. Independence is an assumption of the random law.
    symbols = np.array([0, 1, 1, 1, 1, 1, 2])
    sampled = symbols[np.random.default_rng(seed).integers(7, size=len(faces))]
    np.testing.assert_array_equal(sampled, log["initial_loads"])
    z = (symbols != 1).astype(float)
    z = (z-z.mean())/z.std()
    np.testing.assert_allclose(z, (7*(symbols-1)**2-2)/sqrt(10))

    # Build the actual finite vertex-face incidence and self-including walk
    # independently. Five-valent vertices must keep their own normalization.
    inc = (np.arange(faces.max()+1)[:, None, None] == faces).any(axis=2).astype(float)
    degree = inc.sum(axis=1)
    assert set(degree) == {5, 6}
    F = inc / degree[:, None]
    C = F @ F.T
    adj = inc @ inc.T
    edges = np.column_stack(np.nonzero(np.triu(adj, k=1)))
    assert np.all(adj[tuple(edges.T)] == 2)
    np.testing.assert_allclose(np.diag(C), 1 / degree)
    np.testing.assert_allclose(C[tuple(edges.T)], 2 / degree[edges].prod(axis=1))
    walk = (adj > 0) / (degree[:, None]+1)
    np.testing.assert_allclose(walk.sum(axis=1), 1)
    heat = F @ np.where(np.asarray(log["initial_loads"]) == 1, -2., 5.) / sqrt(10)
    kernel = law.Tide()
    kernel.open(dict(log, seed=seed), edges)
    for j in range(min(8, log["passes"])):
        np.testing.assert_allclose(kernel.mean, heat, atol=1e-14)
        np.testing.assert_allclose(kernel.share(), 1/(1+np.exp(sqrt(j+1)*heat)))
        kernel.commit_rate(None)
        heat = walk @ heat


if __name__ == "__main__":
    for j, r, variance, covariance in table():
        print(j, r, variance, covariance, (j+1)*variance, (j+1)*covariance)
