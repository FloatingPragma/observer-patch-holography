"""A core and rim from uniform sharp layouts on the registered nine."""

import json

import numpy as np
from scipy.linalg import eigh

from ..baryons import end_watch, split_cost
from ..row_13.embedding import chart, embedding
from ..world.frames import admit
from . import profile

WIDTH, DRAWS = 2**18, 12
UNIT = 10**8


def radii(homes):
    counts = np.asarray(admit(homes))[:9]
    r = np.abs(np.arange(9) - 4)
    assert np.all(counts - counts.min(axis=0) == r[:, None])
    return r


def bounds(u):
    # A Hermitian projection produces trial columns only.
    a = (0.5 - 0.1355j) * u
    _, v = eigh((a + a.conj().T).toarray(), driver="evd")
    uv = u @ v
    z = (v.conj() * uv).sum(axis=0)
    z /= abs(z)
    residual = np.linalg.norm(uv - v * z, axis=0) + 1.1e-10
    chord, err = end_watch.gaps(z, residual)
    assert chord.min() > 2.39e-5 and np.linalg.norm(err) < 2e-5
    return v


def cost_error(width=WIDTH):
    leakage = min(1, 2 / (width * 2.39e-5)) ** DRAWS
    return np.sqrt(1260) * leakage + 4 * 2e-5 + 1e-7


def record(x):
    return np.rint(UNIT * x).astype(np.int64).tolist()


def trial(g, companion, r):
    w = g.data[0]
    use = w[:, 9] == companion
    ids = np.repeat(use, 5)
    q = np.asarray(profile.v5.Q)[w[use, :9]] / 3
    assert q.shape == (252, 9)
    steps = [
        (g.layer(layer)[ids][:, ids], g.generator(layer)[ids][:, ids])
        for layer in split_cost.LAYERS
    ]
    a, b, c, d = (step for step, _ in steps)
    v = bounds(d @ c @ b @ a)
    # One column per uniformly chosen sharp layout. No fitted input phases.
    det = split_cost.split(g, companion)[ids]
    coeff = det.conj().T @ v
    weights = np.stack(
        [
            (abs(coeff) ** 2).mean(0),
            abs(coeff.sum(0)) ** 2 / 252,
            np.full(len(v), 1 / len(v)),
        ]
    )
    assert np.max(abs(weights.sum(1) - 1)) < 1e-11
    price = np.zeros(len(v))
    for gate, h in steps:
        price += (v.conj() * (h @ v)).sum(0).real
        v = gate @ v
    mean = weights @ (abs(v.reshape(252, 5, -1)) ** 2).sum(1).T @ q
    radial = np.stack([mean[:, r == k].sum(1) for k in range(5)], axis=1)
    # Direct, undelayed controls. All launch and stopping trials are fresh.
    x = det.toarray().astype(complex) / np.sqrt(252)
    visits = {}
    for t in range(129):
        if t in (0, 32, 64, 128) or t >= 27:
            sharp = (abs(x) ** 2).reshape(252, 5, -1).sum((1, 2)) @ q
            if t >= 27:
                shell = np.bincount(r, weights=sharp)
                sign = [1, 1, 1, -1, -1] if companion == 4 else np.ones(5)
                assert min(shell * sign) > 0.002
            if t in (0, 32, 64, 128):
                coherent = (abs(x.sum(1)) ** 2).reshape(252, 5).sum(1) @ q
                visits[str(t)] = record(np.stack([sharp, coherent]))
        if t < 128:
            x = steps[t % 4][0] @ x
    return {
        "sites": record(mean),
        "shells": record(radial),
        "action": record(weights @ price),
        "no_delay": visits,
    }


def report():
    reg = chart()
    profile.register(dict(reg, active=list(map(list, split_cost.LAYERS))))
    r = radii(reg["holders"])
    g = profile.source.guide(False)
    embedding(g)
    return {
        "manifest": reg["manifest"],
        "homes": reg["holders"],
        "unit": UNIT,
        "width": WIDTH,
        "draws": DRAWS,
        "rows": ["split", "coherent", "uniform_singlet"],
        "N": trial(g, 4, r),
        "P": trial(g, 5, r),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
