"""Compare a detector coupled to a boundary gradient with one reading the sum."""

import argparse
from math import log, sqrt
from pathlib import Path
import json

import numpy as np

from ...chime import sphere
from ...unison_loom import balance, reader
from .. import clock
from . import passive
from .measure import archives, HANDS, matched

LIMIT = 64
SLIP = 1e-6
ANGLES = {"spindle": (clock.LOW, clock.LOW * clock.RHO), "loom": (0.0, clock.LOW)}


def response(eigenvalues):
    """First layer as a fraction of the sum, for nonconstant modes only."""
    x = np.asarray(eigenvalues)
    if not (x > 0).all():
        raise ValueError("A constant mode has no determined potential")
    r = 2 / (2 + x + np.sqrt(x * (x + 4)))
    depths = np.arange(2, LIMIT + 1)
    f = (
        (1 - r[:, None])
        * (1 + r[:, None] ** (2 * depths - 1))
        / (1 - r[:, None] ** (2 * depths))
    )
    # Eliminate a unit vertical conductance in series with the remaining stack.
    last = np.ones_like(x)
    for column in f.T:
        last = 1 / (1 + 1 / (x + last))
        np.testing.assert_allclose(column, last, atol=1e-13, rtol=0)
    tail = np.maximum(0, f[:, -1] - (1 - r))
    f[:, -1] = 1 - r
    return (1 - f) / x[:, None], tail / x


def spectrum(d):
    x, u = np.linalg.eigh(d @ d.T)
    if abs(x[0]) > 1e-10 or x[1] < 1e-8:
        raise ValueError("Unexpected constant mode")
    return u[:, 1:], *response(x[1:]), x[1:]


def origins(mesh, words):
    left = words[mesh.pair[:, 0], :, mesh.slot[:, 0]].T
    right = words[mesh.pair[:, 1], :, mesh.slot[:, 1]].T
    result = []
    for a, b in zip(left, right, strict=True):
        move = (abs(a // 27 - b // 27) == 1) & (a // 27 != a // 3 % 3)
        origin = np.arange(mesh.n)
        for group in mesh.visits:
            i, j = mesh.pair[group[move[group]]].T
            origin[i], origin[j] = origin[j], origin[i]
        result.append(origin)
    return np.array(result)


def design(info, contrast, eigen):
    """Predict all phases before opening either hand's outcome column."""
    mesh = reader.layout(info)
    words = sphere._codes(info).reshape(mesh.n, -1, 3)[:, : clock.STOP].astype(int)
    ask = (words // 27 != words // 3 % 3).any(axis=2).T.astype(int)
    data = clock.design(info, contrast, ask)
    check = clock.design(info, contrast, ask, native=True)
    for k in ("write", "receiver", "age", "stay"):
        np.testing.assert_array_equal(data[k], check[k])
    error = 2 * (
        np.abs(data["poly"] - check["poly"]).sum(axis=1)
        + np.abs(data["high"] - check["high"])
    )
    peak = float(np.max(error, initial=0))
    if not peak < SLIP / 2:
        raise ArithmeticError("Inconsistent amplitudes")
    data = data[~data["stay"]]
    where = data["write"] - 1, data["receiver"]
    source = origins(mesh, words)[where]
    destination = where[1]
    # The arriving hand used links from BEFORE this write. A prior move
    # would have caused a read and a reset, so one endpoint pair suffices.
    q = words[:, :, 0].T // 27 - words[:, 0, 0] // 27
    if np.any(q.sum(axis=1)):
        raise ValueError("Nonneutral total change")
    u, kernel, tail, values = eigen
    integral = np.cumsum(q @ u, axis=0)
    coefficients = (
        reader.H * (5 / 6) * integral[where[0]] * (u[source] - u[destination])
    )
    phase = coefficients @ kernel
    bound = np.abs(coefficients) @ tail
    pairs = mesh.n * source + destination
    readings = []
    for hand in HANDS:
        low, high = ANGLES[hand]
        a = data["poly"] @ np.exp(-1j * low * np.arange(clock.STOP + 1))
        b = data["high"] * np.exp(-1j * high * data["age"])
        readings.append((abs(a) ** 2 + abs(b) ** 2, 2 * a.conj() * b))
    return (
        pairs,
        phase,
        bound,
        readings,
        where,
        peak,
        passive.envelope(coefficients, values),
    )


def residual(group, z, desired):
    """Remove two nuisance columns per directed pair. Check leakage separately."""

    def add(x):
        return np.bincount(group, weights=x)

    u, v = z.real, z.imag
    gram = np.array([[add(u * u), add(u * v)], [add(u * v), add(v * v)]]).transpose(
        2, 0, 1
    )
    rhs = np.stack((add(u * desired), add(v * desired)), axis=1)
    beta = (np.linalg.pinv(gram, rcond=1e-11, hermitian=True) @ rhs[:, :, None])[
        :, :, 0
    ]
    w = desired - beta[group, 0] * u - beta[group, 1] * v
    return w, float(np.hypot(add(w * u), add(w * v)).sum())


def test_direction(group, center, z, outcome, phi, bound):
    """No fitted signs. The phase offset itself may be arbitrary in each group."""
    alt = z * np.exp(1j * phi)
    w, leak = residual(group, alt, z.real)
    size = float(np.linalg.norm(w))
    if not size > 0:
        raise ArithmeticError("Empty discriminator")
    observed = float(w @ (outcome - center))
    err = SLIP * abs(w).sum()
    delta = np.sum(abs(w) * abs(z) * bound)
    return dict(
        margin=float((observed - leak - err - delta) / size),
        native=float(max(0, abs(observed - w @ z.real) - err) / size),
        leakage=leak / size,
        tail=float(delta / size),
    )


def score(data):
    pair, phase, bound = map(np.concatenate, zip(*(r[:3] for r in data), strict=True))
    groups, index = np.unique(pair, return_inverse=True)
    limits = np.concatenate([row[5] for row in data])
    out = dict(
        events=len(pair),
        pairs=len(groups),
        error=max(r[4] for r in data),
        reject=sqrt(log(1000) / 2),
        native_limit=sqrt(log(4 * (LIMIT - 1) / 0.01) / 2),
        passive={},
        passive_limit=sqrt(log(2000) / 2),
    )
    for j, h in enumerate(HANDS):
        c, z, y = map(np.concatenate, zip(*(r[3][j] for r in data), strict=True))
        out[h] = {}
        out["passive"][h] = passive.score(c, z, y, limits, SLIP)
        for depth, phi in enumerate(phase.T, 2):
            out[h][str(depth) if depth < LIMIT else "tail"] = test_direction(
                index.ravel(), c, z, y, phi, bound if depth == LIMIT else 0
            )
    return out


def measure(root, *, confirmation=False):
    data = []
    chart = None
    for _, info, tape, a, b in matched(archives(root, confirmation=confirmation)):
        contrast = tape["lo"] - tape["hi"]
        d = balance.design(info)[0]
        if chart is None:
            chart = d, spectrum(d)
        np.testing.assert_array_equal(d, chart[0])
        pair, phase, bound, rows, where, peak, limits = design(
            info, contrast[: clock.STOP], chart[1]
        )
        for h, signs in enumerate((a, b)):
            if not np.isin(signs[where], [-1, 1]).all():
                raise ValueError("Missing sign")
            rows[h] += (signs[where] > 0,)
        data.append((pair, phase, bound, rows, peak, limits))
    return score(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level2", type=Path)
    parser.add_argument("--confirmation", action="store_true")
    args = parser.parse_args()
    result = measure(args.level2, confirmation=args.confirmation)
    print(json.dumps(result, indent=2, allow_nan=False))
