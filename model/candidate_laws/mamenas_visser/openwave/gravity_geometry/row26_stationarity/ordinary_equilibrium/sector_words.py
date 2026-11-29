"""Faithful twelve-reader preparations and equilibrium variations on the native cell."""

import numpy as np
from scipy.linalg import null_space
from scipy.special import logsumexp

from surface import (
    CENTER,
    EDGES,
    GAIN,
    MATCH,
    coordinates,
    edge_lengths,
    geometry_gradient,
    price,
    reconstruct,
    surface,
)

NUM_WORDS = 4096
BITS = np.arange(12)
WORD = np.arange(NUM_WORDS)
SPINS = 1 - 2 * ((WORD[:, None] >> BITS) & 1)
PAIR = (SPINS[:, EDGES[:, 0]] * SPINS[:, EDGES[:, 1]]).astype(float)
PARITY = SPINS.prod(axis=1)
DIMER = np.where(MATCH)[0]
CROSS = np.where(~MATCH)[0]
TAUS = (1 / 64, 1 / 128)
PATHS = (
    "one_dimer",
    "one_cross",
    "mixed",
    "parity",
    "scale",
    "fixed_split",
    "fixed_local",
)


def distribution(rho):
    p = np.prod(1 + rho * PAIR[:, MATCH], axis=1) / NUM_WORDS
    if abs(p.sum() - 1) > 1e-13:
        raise ValueError("Initial word is not normalized")
    return p


def entropy(p):
    return -np.dot(p, np.log(p))


def moment_lift(p0, change):
    p = p0 + PAIR @ change / NUM_WORDS
    if np.min(p) <= 0 or abs(p.sum() - 1) > 1e-12:
        raise ValueError("Sector programming outside the faithful domain")
    return p


def prepare(rho, name, t):
    p0 = distribution(rho)
    m0 = rho * MATCH
    pts = coordinates(CENTER + GAIN * rho, CENTER)
    if name == "ordinary" or t == 0:
        return p0
    if name == "ceiling_split":
        from scipy.optimize import brentq
        from surface import orbit_geometry

        u = CENTER + GAIN * (rho + t)
        target_volume = surface(pts)[1]
        d = brentq(
            lambda v: orbit_geometry(u, v)[1] - target_volume,
            CENTER - 0.03,
            CENTER + 0.03,
            xtol=6e-16,
        )
        scores = np.column_stack(
            [PAIR[:, MATCH].sum(axis=1) - 6 * rho, PAIR[:, ~MATCH].sum(axis=1)]
        )
        cov = scores.T @ (p0[:, None] * scores)
        shifts = np.array([6 * t, 24 * (d - CENTER) / GAIN])
        p = p0 * (1 + scores @ np.linalg.solve(cov, shifts))
        if np.min(p) <= 0:
            raise ValueError("Two-score displacement exceeds full support")
        return p
    if name == "parity":
        p = p0 + t * PARITY / NUM_WORDS
        if np.min(p) <= 0:
            raise ValueError("Parity preparation is not positive")
        return p
    if name in ("one_dimer", "one_cross", "mixed"):
        score = {
            "one_dimer": PAIR[:, DIMER[0]],
            "one_cross": PAIR[:, CROSS[0]],
            "mixed": (
                2 * PAIR[:, DIMER[1]]
                - PAIR[:, DIMER[3]]
                + PAIR[:, CROSS[4]]
                + PAIR[:, CROSS[7]]
            )
            / 3,
        }[name]
        logp = np.log(p0) + t * score
        return np.exp(logp - logsumexp(logp))
    if name == "scale":
        moved = pts * (1 + GAIN * t / (10 * CENTER))
    elif name in ("fixed_split", "fixed_local"):
        moved = coordinates(CENTER + GAIN * (rho + t / 4), CENTER)
        if name == "fixed_local":
            moved[0] += GAIN * t / 3 * pts[0] / np.linalg.norm(pts[0])
            moved[5] += GAIN * t / 5 * pts[8] / np.linalg.norm(pts[8])
        moved *= (surface(pts)[1] / surface(moved)[1]) ** (1 / 3)
    else:
        raise ValueError(name)
    return moment_lift(p0, (edge_lengths(moved) - CENTER) / GAIN - m0)


def stability(rho, step):
    p = distribution(rho)
    pts = coordinates(CENTER + GAIN * rho, CENTER)
    eta, mu = price(rho)
    G = np.array([eta, -mu])
    lengths = edge_lengths(pts)
    matrices = []
    for v in np.eye(30):
        pp, pm = (
            reconstruct(lengths + sign * GAIN * step * v, pts) for sign in (1, -1)
        )
        matrices.append(
            GAIN * G @ (geometry_gradient(pp) - geometry_gradient(pm)) / (2 * step)
        )
    g = np.stack(matrices)
    mom = PAIR - p @ PAIR
    h = (g + g.T) / 2 - np.linalg.inv(mom.T @ (p[:, None] * mom))
    vdir = geometry_gradient(pts)[1]
    q = null_space(vdir[None, :])
    return np.linalg.eigvalsh(q.T @ h @ q)
