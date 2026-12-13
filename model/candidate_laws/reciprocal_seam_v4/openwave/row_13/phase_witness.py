"""Stationary phase scores and matching mixtures for every shorter delay bank."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from ..row_15 import phase_price as p

SOURCE = Path(p.__file__).with_suffix(".json")
UNIT = 10**7
DEN = 10**9
C, D, N, P = slice(6), slice(6, 22), slice(3), slice(3, 6)

# Post-hoc design. Only the integer checks, not optimality of a fit, are used.
SHORT = [
    -8814,
    -22582,
    -25337,
    -25677,
    19064,
    -29940,
    23668,
    21055,
    -30763,
    102989,
    50978,
    95865,
    377994,
    470,
    119529,
    45277,
]
LONG = [
    -11,
    -205,
    0,
    -42,
    109,
    0,
    60,
    0,
    -398,
    529,
    0,
    706,
    1050,
    0,
    0,
    0,
    170,
    385,
    1,
    0,
    -31,
    -66,
    0,
    446,
    -472,
    -91,
    394,
    -1362,
    0,
    487,
    -342,
    241,
    0,
    -220,
    -718,
    -1,
    130,
    -815,
    0,
    -518,
]


def positive(h):
    """Strict Sylvester test via fraction-free elimination."""
    h = h.astype(object)
    assert np.array_equal(h, h.T)
    prev = 1
    while h.size:
        pivot = h[0, 0]
        assert pivot > 0
        h = (pivot * h[1:, 1:] - h[1:, :1] * h[:1, 1:]) // prev
        prev = pivot


def hermitian(a, b):
    return np.block([[a, -b], [b, a]])


def calibrated(ports):
    x, y = (2 * np.array(ports, dtype=int) - UNIT).transpose(1, 0, 2, 3)
    xt, yt = x.swapaxes(1, 2), y.swapaxes(1, 2)
    # Hermitian quadratures in units of 1/(2*UNIT)
    return tuple(
        np.stack(pair, axis=1).reshape(-1, 22, 22)
        for pair in ((x + xt, y + yt), (y - yt, xt - x))
    )


def score(ab, groups, weights, floor, ceiling):
    a, b = (np.einsum("i,ijk->jk", weights, h[: len(weights)]) for h in ab)
    scale = sum(abs(t) for t in weights)
    bounds = []
    for group, sign, bound in zip(groups, (1, -1), (floor, ceiling), strict=True):
        h = hermitian(a[group, group], b[group, group])
        n = len(h) // 2
        positive(sign * (h - 2 * scale * bound * np.eye(2 * n, dtype=int)))
        bounds.append(bound - sign * 3 * n)
    assert bounds[0] > bounds[1]
    return dict(
        weights=weights,
        weight_sum=scale,
        nominal_lower_upper=[floor, ceiling],
        adverse_lower_upper=bounds,
        minimum_gap=bounds[0] - bounds[1],
    )


def candidate(a, b):
    """Find a strictly positive matrix near the orthogonal complement."""
    h = (a + 1j * b) / (2 * UNIT)
    k, n, _ = h.shape
    g = h.reshape(k, -1)
    u, s, _ = np.linalg.svd(np.column_stack((g.real, g.imag)), full_matrices=False)
    basis = ((u / s).T @ g).reshape(h.shape)

    def trial(x):
        e, v = np.linalg.eigh(np.einsum("i,ijk->jk", x, basis))
        f = np.maximum(1 - e, 0)
        w = (v * f) @ v.conj().T + 0.01 * np.eye(n)
        return w, f @ f / 2 - 0.01 * e.sum(), -np.einsum("ji,kij->k", w, basis).real

    result = minimize(
        lambda x: trial(x)[1:],
        np.zeros(k),
        jac=True,
        method="L-BFGS-B",
        options=dict(maxiter=500, ftol=1e-14, gtol=1e-9),
    )
    w, _, d = trial(result.x)
    w += np.einsum("i,ijk->jk", d, basis)
    w = (w + w.conj().T) / 2
    return tuple(np.rint(z * DEN).astype(int).astype(object) for z in (w.real, w.imag))


def overlap(ab, groups, m):
    u, v = (len(range(22)[g]) for g in groups)
    n = u + v
    a, b = np.zeros((2, 2 * m + 1, n, n), dtype=int)
    for h, mat in zip((a, b), ab, strict=True):
        h[:-1, :u, :u] = mat[: 2 * m, groups[0], groups[0]]
        h[:-1, u:, u:] = -mat[: 2 * m, groups[1], groups[1]]
    np.fill_diagonal(a[-1], 2 * UNIT * np.array([1] * u + [-1] * v))
    x, y = candidate(a, b)

    # Gram, rounded density margin, size and residual. All checks use Python ints.
    g = np.concatenate((a, b), axis=2).reshape(len(a), -1).astype(object)
    positive(g @ g.T - (2 * UNIT // 50) ** 2 * np.eye(len(g), dtype=int))
    positive(hermitian(x, y) - (DEN // 125) * np.eye(2 * n, dtype=int))
    norm, perturb = (4, 200) if m == 7 else (9, 20)
    assert (x * x + y * y).sum() < (norm * DEN) ** 2
    r = g @ np.concatenate((x, y), axis=1).reshape(-1)
    assert r @ r < (2 * UNIT * DEN // 10**6) ** 2
    # Uniform perturbation under the port error. Even after correction W stays positive.
    assert 9 * 2 * m * (u * u + v * v) < perturb**2
    assert (10 + norm * perturb) * 125 < UNIT // 50 - perturb
    return dict(
        sweeps=m,
        dimension=[u, v],
        singular_floor=UNIT // 50,
        perturbation_bound=perturb,
        witness_floor=UNIT // 125,
        witness_norm_ceiling=norm * UNIT,
        residual_bound=10,
    )


def read(mounted=False):
    raw = SOURCE.read_bytes()
    data = json.loads(raw)
    assert data["unit"] == UNIT
    assert data["manifest_sha256"] == p.f.e.m.source(mounted)[0]["manifest_sha256"]
    assert data["free_beat_sha256"] == sha256(p.SOURCE.read_bytes()).hexdigest()
    ab = calibrated(data["sweep_ports"])
    return dict(
        release=data["release"],
        manifest_sha256=data["manifest_sha256"],
        phase_price_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        compact_split=score(ab, (C, D), SHORT, 34433, 34238),
        compact_split_long=score(ab, (C, D), LONG, 34644, 15340),
        neutral_positive=score(ab, (N, P), [0, 0, 1, -1], 54591, 33495),
        compact_split_overlap=overlap(ab, (C, D), 7),
        neutral_positive_overlap=overlap(ab, (N, P), 1),
    )


if __name__ == "__main__":
    p.f.e.cli(read, __file__)
