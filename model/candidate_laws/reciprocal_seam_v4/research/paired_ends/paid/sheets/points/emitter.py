"""Local occupied-port exchanges, work pointers and signed arm counts."""

from dataclasses import dataclass
from math import pi, sqrt

import numpy as np

from .... import guide
from ... import spatial
from .. import bench
from . import GRID, LIMIT, OFFERS, PAIRS, Q, SHARED, SIZE, T, TAPS


@dataclass(frozen=True)
class Lines:
    momentum: np.ndarray
    velocity: np.ndarray
    energy: np.ndarray
    internal: np.ndarray
    weight: float


def modes(array, change="common"):
    """Trace over the 32 individual input seats. Retain the full low spectrum."""
    if change not in ("common", "slow", "flip", "ladder"):
        raise ValueError("Unknown motion")
    if (not 116 <= array.period <= 136 or max(map(abs, array.shift)) > 64
            or not .75 <= array.coupling <= 1 or abs(array.fee) > .12):
        raise ValueError("Outside the mode bound")
    axis = np.arange(-19, 20)
    a, b, j = np.stack(np.meshgrid(axis, axis, np.arange(-1, 2)), axis=-1).reshape(-1, 3).T
    drift = Q*(a*array.shift[0]+b*array.shift[1])/array.period
    step = 2*pi*j/array.period
    p = drift+step
    k = np.column_stack((a*Q, b*Q, p))
    y = T*spatial.SLOPE*np.sin(k)
    y[:, 2] *= {"slow": .9, "flip": -1}.get(change, 1.)
    diagonal = (1-np.cos(k))**2/2
    if change == "ladder":
        # Preserve the pure surface and zero-surface branches. Remove the
        # mixed term while keeping the register, routes and spin dimension.
        u, v = (1-np.cos(drift))**2/2, (1-np.cos(step))**2/2
        diagonal[:, 2] = u+v-u*v/2
        y[:, 2] = T*spatial.SLOPE*np.copysign(
            np.hypot(np.sin(drift), np.sin(step)), np.where(j == 0, drift, step))
    d = 1+np.sum(diagonal, axis=1)
    link = d[:, None, None]*np.eye(8)-2*np.eye(8, k=-1)
    gap = T*guide.RATE*array.coupling/4*np.linalg.svd(link, compute_uv=False)[:, -1]
    energy = np.hypot(gap, np.linalg.norm(y, axis=1))
    if min(energy) <= abs(array.fee):
        raise ValueError("Filled reference crossed")
    return Lines(k, y, energy, gap, 1/(16*SIZE**2*array.period))


def contrast(lines, array, side, setting):
    if setting == "parity":
        return side*lines.internal/lines.energy
    x, y, z, axis = (PAIRS | SHARED)[setting]
    phase = lines.momentum @ [x, y, z*side*array.separation]
    if axis is None:
        return np.cos(phase)
    return side*np.sin(phase)*lines.velocity[:, axis]/lines.energy


def primitive(t):
    """Integrals of cos²(πx/2) and x cos²(πx/2), lower endpoint −1."""
    u = np.clip(t, -1., 1.)
    a = (1+u+np.sin(pi*u)/pi)/2
    b = (u*u-1)/4+(u*np.sin(pi*u)+(1+np.cos(pi*u))/pi)/(2*pi)
    return np.where(t <= -1, 0., np.where(t >= 1, 1., a)), np.where(abs(t) >= 1, 0., b)


def pointer(work):
    """Cosine pointer followed by unbiased rounding to a meter mark."""
    w = GRID*bench.WIDTH
    x = work*GRID
    marks = np.floor(x).astype(int)[:, None]+np.arange(-1, 3)
    r = (marks-x[:, None])/w
    a, b = primitive(r-1/w)
    c, d = primitive(r)
    e, f = primitive(r+1/w)
    mass = (1-w*r)*(c-a)+w*(d-b)+(1+w*r)*(e-c)-w*(f-d)
    if np.min(mass) < -1e-13 or max(abs(mass.sum(axis=1)-1)) > 1e-13:
        raise ArithmeticError("Pointer integration")
    return marks, np.maximum(mass, 0.)


def work_bounds(array, side, change):
    """Expected total work per offer, including transfers above range and refusals."""
    v = spatial.SLOPE
    # Uniform momentum trace of d² plus the off-diagonal link square.
    # Per axis, (1−cos k)²/2 has mean 3/4 and variance 17/32.
    internal = (1+3*.75)**2+3*17/32+4*7/8
    scale = array.coupling*guide.RATE/4
    low = T**2*(v**2*(2+.9**2)/2+scale**2*internal)
    high = T**2*(v**2*1.5+scale**2*internal)
    limit = T*sqrt(v**2*3+(9*scale)**2)
    if change == "ladder":
        low = T**2*(v**2+scale**2*(1+4*7/8))
        limit = T*sqrt(v**2*4+(9*scale)**2)
        high = limit**2
    if 2*limit+bench.WIDTH >= 1024:
        raise ValueError("Store too small")
    return [(low/limit+side*array.fee)/2, (3*sqrt(high)+side*array.fee)/2]


def sample(array, change, side, rng, spin_rng):
    if side not in (-1, 1):
        raise ValueError("Unknown stock")
    lines = modes(array, change)
    marks, mass = pointer(lines.energy+side*array.fee)
    keep = (marks > 0) & (marks <= LIMIT*GRID) & (mass > 0)
    bins, index = np.unique(marks[keep], return_inverse=True)
    total = np.bincount(index, weights=mass[keep])*lines.weight
    outside = .5-total.sum()

    def draw(weights, generator):
        # Marginalize over the random arm and retain every missed transfer.
        probs = np.r_[weights.ravel(), outside, .5]
        if min(probs) < 0 or abs(sum(probs)-1) > 1e-12:
            raise ArithmeticError("Offer normalization")
        hits = generator.multinomial(OFFERS//16, probs, size=16).sum(axis=0)
        return hits[:-2].reshape(weights.shape), hits[-2:].tolist()

    counts, rest = draw(total, rng)
    rows = [counts]
    other = {"local": rest}
    for name in TAPS:
        score = contrast(lines, array, side, name)
        first = np.bincount(index, weights=(mass*(1+score[:, None])/2)[keep])*lines.weight
        signs, other[name] = draw(np.array([first, np.maximum(total-first, 0)]),
                                  rng if name in PAIRS else spin_rng)
        rows.extend(signs)
    table = np.column_stack((bins, *rows))
    return dict(lines=table[np.any(table[:, 1:], axis=1)].tolist(), other=other,
                work_bounds=work_bounds(array, side, change))
