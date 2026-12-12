"""Infer an interaction scale and response from visibility alone. No chart imports."""

import numpy as np
from scipy.optimize import brentq


def gram(single, joint, signs):
    n = len(single)
    r = np.diag(-np.log(single))
    i, j = np.triu_indices(n, 1)
    r[i, j] = r[j, i] = 0.5 * signs * (-np.log(joint) - r[i, i] - r[j, j])
    return r


def second(x, t):
    return 4 * x / (1 + (x / t) ** 2)


def scale(x, total, weights=1):
    if not 0 < total < 4 * sum(x * weights):
        raise ValueError(
            "The two waits cannot come from a nonempty passive vacuum with this calibration."
        )
    return brentq(
        lambda t: weights @ second(x, t) - total
        if np.ndim(weights)
        else sum(second(x, t)) - total,
        1e-14,
        1e5,
        xtol=1e-15,
    )


class Inference:
    def __init__(self, first, total, error, single=None):
        x, v = np.linalg.eigh(first)
        if x[0] < -error or x[-1] <= error:
            raise ValueError("loss matrix or precision")
        ok = x > error
        self.basis = v[:, ok]
        self.x = x[ok]
        weights = 1 if single is None else self.basis[single] ** 2
        self.scale = scale(self.x, total, weights)
        self.angles = 2 * np.arctan(self.x / self.scale)
        self.dc = np.eye(len(x)) - self.basis @ self.basis.T
        self.next = (self.basis * second(self.x, self.scale)) @ self.basis.T

    def response(self, contacts, waits):
        v = self.basis[contacts, :]
        static = self.dc[np.ix_(contacts, contacts)]
        a = self.angles
        n = np.arange(waits)[:, None]

        def project(coeff):
            return np.einsum("ik,tk,jk->tij", v, coeff, v)

        pulse = static + project(np.cos((n + 0.5) * a) / np.cos(a / 2))
        loss = project(self.scale * (1 - np.cos(n * a)) / np.sin(a))
        phase = self.scale * (
            n[:, :, None] * static + project(np.sin(n * a) / np.sin(a))
        )
        z = []
        for i in range(3):
            j, k = [x for x in range(3) if x != i]
            z.append(
                np.stack(
                    [
                        np.exp(
                            -loss[:, i, i]
                            - 1j
                            * (
                                phase[:, i, i]
                                + 2 * b * phase[:, i, j]
                                + 2 * c * phase[:, i, k]
                            )
                        )
                        for b, c in [(0, 0), (1, 0), (0, 1), (1, 1)]
                    ],
                    axis=1,
                )
            )
        return pulse, np.array(z)
