"""One ordered area reading on multiple rims of the signed-pulse menu."""

import json
from math import acosh, log, sinh, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from . import area_modes as modes

OUT = Path(__file__).with_suffix(".json")
U, MID, V = modes.RADII
UNIT = np.eye(4)


def source():
    h, m, e, p = modes.forms()
    a = np.linalg.inv(np.linalg.cholesky(h))
    return a @ e @ a.T, a @ (p + m / 4) @ a.T


def cumulative(energy, moment, r, eta):
    return (energy - sqrt(1 - r**2) * moment) / (2 * r * eta) - r**2 * UNIT


def bins(data, rims, eta):
    z = np.array([cumulative(*data, r, eta) for r in rims])
    p = np.diff([0, *(r * r for r in rims), 1])
    return p, np.diff(
        z, axis=0, prepend=np.zeros_like(z[:1]), append=np.zeros_like(z[:1])
    )


def primitive(y):
    """Integral of (1,a,b) outer product in d(r²), a=1/(4r³), b=a/q, y=1/r descending."""
    t = acosh(y)
    x = y / 2
    z = sqrt(y**2 - 1) / 2
    xx = y**4 / 32
    xz = (3 * t / 8 + sinh(2 * t) / 4 + sinh(4 * t) / 32) / 8
    zz = (y**4 / 4 + y**2 / 2 + log(y**2 - 1) / 2) / 8
    return np.array([[-1 / y**2, x, z], [x, xx, xz], [z, xz, zz]])


def operator(data, rims, eta):
    """Rims=None tests the entire interval U to V."""
    p, gaps = bins(data, rims if rims else (U, V), eta)
    rows = gaps.reshape(len(p), -1)
    if rims:
        return (rows.T / p) @ rows
    # Replace the annular bin by its exact integral of squared density.
    e, j = data
    basis = np.stack((-UNIT, -e / eta, j / eta)).reshape(3, -1)
    ends = rows[[0, -1]]
    return (ends.T / p[[0, -1]]) @ ends + basis.T @ (
        primitive(1 / U) - primitive(1 / V)
    ) @ basis


def certify(data, rims, pairs=None):
    budget = 2 * (1 - 1 / pairs) if pairs else 2
    eta = brentq(
        lambda x: np.linalg.eigvalsh(operator(data, rims, x))[-1] - budget, 38, 60
    )
    values, vectors = np.linalg.eigh(operator(data, rims, eta))
    witness = vectors[:, -1].reshape(4, 4)
    witness = (witness + witness.T) / 2
    witness /= np.copysign(np.linalg.norm(witness), np.trace(witness))
    p, gaps = bins(data, rims or (U, V), eta)
    densities = np.einsum("ij,kij->k", witness, gaps[:-1]) / p[:-1]
    if not rims:
        e, j = data
        end = (j / sqrt(1 - V**2) - e) / (4 * eta * V**3) - UNIT
        densities = np.r_[densities[0], np.sum(witness * end)]
    min_eigenvalue = np.linalg.eigvalsh(witness)[0]
    if min_eigenvalue <= 0 or min(densities) <= 0:
        raise ValueError("This construction gives no matching lower bound")
    return dict(
        rims=list(rims) if rims else "continuous 1/4 to 1/2",
        eta=eta,
        cost=values[-1],
        minimum_eigenvalue=min_eigenvalue,
        minimum_density=min(densities),
        cost_eta44=np.linalg.eigvalsh(operator(data, rims, 44))[-1],
    )


def report():
    data = source()
    return dict(
        scope="Simulated sign quadrature, one ordered bounded measurement. Limits of equal angular weights.",
        certificates=[certify(data, rims) for rims in ((U, V), (U, MID, V), None)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
