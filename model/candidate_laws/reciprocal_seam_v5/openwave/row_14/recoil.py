"""Symmetric phase or unread charge intervention between two delayed v5 trials."""

import json

import numpy as np

from . import uniform as u

SCORES = ("action", "electric", "odd", "centre", "rim")
NORMS = (25, 12, 13, 1, 2)
SIGNS = (1, 1, 1, 1, -1)
# Sufficient comparison thresholds on the split lottery, before finite errors.
FLOORS = (0.00095, 0.00015, 0.00072, 0.000014, 0.00004)


def pencil_error(width=u.WIDTH):
    leak = min(1, 2 / (width * 2.39e-5)) ** u.DRAWS
    d = 4.01 * 2e-5
    f = np.sqrt(1260) * leak + d
    rho = leak / np.sqrt(252) + d / 252
    return 2 * np.sqrt(5) * (f / 252 + 1.001 * rho) + 1e-7


def pencil(v, weights, rho, effect):
    # Trace out each layout's five colour coordinates after multiplying blocks.
    f = (v * effect) @ v.conj().T
    c = (f * rho.T).reshape(252, 5, 252, 5).real.sum((1, 3))
    assert abs(c.sum() - weights @ effect) < 1e-9
    c = (c + c.T) / 2
    return np.diag(c.sum(1)) - c


def certify(lap, sign, floor):
    # Positive definiteness on the complement of the known constant.
    assert max(abs(lap.sum(1))) < 1e-12
    shifted = sign * lap + (2 * floor / 252) - floor * np.eye(252)
    factor = np.linalg.cholesky(shifted)
    assert np.linalg.norm(factor @ factor.T - shifted) < 1e-10
    return np.linalg.eigvalsh(sign * lap)[1]


def trial(g, companion, r):
    keep = g.data[0][:, 9] == companion
    ids = np.repeat(keep, 5)
    words = g.data[0][keep, :9]
    q = np.asarray(u.profile.v5.Q)[words]
    flux = q.cumsum(1)
    assert np.max(abs(flux)) <= 6
    steps = [
        (g.layer(layer)[ids][:, ids], g.generator(layer)[ids][:, ids])
        for layer in u.split_cost.LAYERS
    ]
    a, b, c, d = [gate for gate, _ in steps]
    v = u.bounds(d @ c @ b @ a)
    source = u.split_cost.split(g, companion)[ids]
    coeff = source.conj().T @ v
    weights = np.stack(
        [
            (abs(coeff) ** 2).mean(0),
            abs(coeff.sum(0)) ** 2 / 252,
            np.full(len(v), 1 / len(v)),
        ]
    )
    price = np.zeros(len(v))
    electric = np.zeros(len(v))
    cost = np.repeat((flux**2).sum(1) / 108, 5)
    x = v
    for gate, h in steps:
        price += (x.conj() * (h @ x)).sum(0).real
        electric += cost @ (abs(x) ** 2)
        x = gate @ x
    probabilities = (abs(v) ** 2).reshape(252, 5, -1).sum(1)
    centre, rim = (q[:, 4] / 3, q[:, [0, 8]].sum(1) / 3)
    effects = np.stack(
        [price, electric, price - electric, centre @ probabilities, rim @ probabilities]
    )
    rho = (v * weights[0]) @ v.conj().T
    layouts = [q == 0, q == -3, q == 1]
    bits = np.stack([label[:, 4] for label in layouts]).astype(float)
    kicks = np.stack([label @ r for label in layouts])
    gaps, shifts, curvature = [], [], []
    for value, sign, floor in zip(effects, SIGNS, FLOORS, strict=True):
        lap = pencil(v, weights[0], rho, value)
        gaps.append(certify(lap, sign, floor))
        shifts.append(-2 * np.diag(bits @ lap @ bits.T))
        curvature.append(-2 * np.diag(kicks @ lap @ kicks.T))
    # Independent contraction. An unread copy changes line populations by
    # half of the sign-flipped transition minus half of the original.
    changes = []
    for bit in bits:
        part = v[np.repeat(bit.astype(bool), 5)]
        flip = np.eye(len(v)) - 2 * (part.conj().T @ part)
        changes.append((weights @ (abs(flip) ** 2).T - weights) @ effects.T / 2)
    changes = np.array(changes).transpose(1, 2, 0)
    assert np.max(abs(changes[0] - shifts)) < 1e-9
    assert np.max(abs(changes[2])) < 1e-9
    return {
        "floor_observed": u.record(np.array(gaps)),
        "baseline": u.record(weights @ effects.T),
        "copy_change": u.record(changes),
        "radial_second": u.record(np.array(curvature)),
        "radial_norm_squared": u.record(
            np.sum((kicks - kicks.mean(1)[:, None]) ** 2, axis=1)
        ),
    }


def report():
    reg = u.chart()
    u.profile.register(dict(reg, active=list(map(list, u.split_cost.LAYERS))))
    r = u.radii(reg["holders"])
    g = u.profile.source.guide(False)
    u.embedding(g)
    return {
        "manifest": reg["manifest"],
        "homes": reg["holders"],
        "draws_each": u.DRAWS,
        "width": u.WIDTH,
        "unit": u.UNIT,
        "preparations": ["split", "coherent", "uniform_singlet"],
        "scores": list(SCORES),
        "questions": ["4", "5", "positive"],
        "N": trial(g, 4, r),
        "P": trial(g, 5, r),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
