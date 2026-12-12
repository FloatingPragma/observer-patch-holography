"""The detector on two unequal, uncentered paths. The herald phase cancels arg <a|b>."""

import numpy as np
from scipy.special import jv, roots_laguerre

Y, W = roots_laguerre(32)


def norm(x):
    return np.vdot(x, x).real


class Paths:
    def __init__(self, a, b):
        self.a, self.b = a, b
        self.r = np.exp(-norm(a - b) / 2)
        self.phase = np.exp(-1j * np.vdot(a, b).imag)
        self.z = 2 * (1 - self.r)
        self.single = (
            np.exp(-norm(a) / 2) * a - self.phase * np.exp(-norm(b) / 2) * b
        ) / np.sqrt(self.z)

    def ports(self, eta=1.0, setting="odd"):
        """Compute the click pattern directly by tracing over unseen output arms."""

        def empty(t):
            # All of the fraction t sent to an ideal counter passes its null test.
            den = np.exp(-t * norm(self.a)) + np.exp(-t * norm(self.b))
            cross = 2 * self.r * np.real(np.exp(-t * np.vdot(self.a, self.b)))
            if setting == "odd":
                return (den - cross) / self.z
            if setting == "even":
                return (den + cross) / (2 * (1 + self.r))
            if setting == "marked":
                return den / 2
            raise ValueError(setting)

        dark, left = empty(eta), empty(eta / 2)
        p = np.array([dark, left - dark, left - dark, 1 - 2 * left + dark])
        if min(p) < -1e-12:
            raise ValueError("negative meter probability")
        return np.maximum(p, 0.0)

    def mean(self):
        return (
            norm(self.a) + norm(self.b) - 2 * self.r * np.vdot(self.a, self.b).real
        ) / self.z

    def laguerre(self, u):
        a, b = np.vdot(u, self.a), np.vdot(u, self.b)
        z = a.conjugate() * b

        def kernel(w):
            return jv(0, 2 * np.sqrt(Y * complex(w))).real

        # Temperature and intensity are absent. Each characteristic-function
        # term is an interference fringe between the indicated paths.
        y = kernel(abs(a) ** 2) + kernel(abs(b) ** 2) - 2 * self.r * kernel(z)
        value = W @ ((1 - Y) * y) / self.z

        def count(w):
            return np.real(w * np.exp(-w))

        check = (
            count(abs(a) ** 2) + count(abs(b) ** 2) - 2 * self.r * count(z)
        ) / self.z
        np.testing.assert_allclose(value, check, atol=2e-11)
        return value

    def kick(self, g):
        """One-sector amplitude after exp(-i sum g X²), up to a common phase."""
        mu = 1 - 1j * g
        v = (-1j * g / mu).conj()

        def out(a):
            return a / mu.conj() * np.exp(-0.5 * (norm(a) + np.sum(v * a**2)))

        return (
            norm(out(self.a) - self.phase * out(self.b)) * np.prod(1 / abs(mu)) / self.z
        )
