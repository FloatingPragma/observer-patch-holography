"""Recover a delivered source and travelling comparison together from U and T."""

import json
from functools import cache
from hashlib import sha256
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import ray_transport as ray

probe = ray.probe
N = 1 << 32
SEED = 202612171513
TRAIN = 24
HELD = (*range(1, 10), *range(25, 29))
OUTPUT = Path(__file__).with_suffix(".json")
SCORES = ("X", "Y", "Z", "active", "activity_times_Y")
FAIL = 1e-6


def encode(f):
    """Real isometry for Hermitian operators of the joint record."""
    i, j = np.triu_indices(f.shape[-1], 1)
    z = f[..., i, j] * sqrt(2)
    return np.concatenate(
        (np.diagonal(f, axis1=-2, axis2=-1).real, z.real, z.imag), axis=-1
    )


@cache
def frame():
    columns = np.hstack([probe.radii.register(k)[0] for k in ("centre", "plus")])
    return np.linalg.qr(columns[:, [0, 1, 2, 3, 5]])[0]


def local(v, a):
    """Terminal X, Y, Z effects, resolving pairs and retaining all misses."""
    occ = probe.hardware()[0]
    ext = np.delete(occ, [a, a + 1], axis=1)
    x, y = [(occ[:, j, None] * ext).T @ v for j in (a, a + 1)]
    total = occ[:, a] + occ[:, a + 1]

    def gram(z):
        return z.conj().T @ z

    double, miss = gram(v[total == 2]), gram(v[total == 0])
    return np.array(
        [
            [gram(x + y) / 2, gram(x - y) / 2, double, miss],
            [gram(x - 1j * y) / 2, gram(x + 1j * y) / 2, double, miss],
            [gram(x), gram(y), double, miss],
        ]
    )


@cache
def survey(joined=True):
    occ, _, periods, _, _ = probe.hardware()
    v = ((occ[:, :8] @ frame())[:, :, None] * occ[:, None, 8:]).reshape(45, 10)
    banks = []
    for _ in range(max(HELD)):
        v = periods[joined][0] @ v
        banks.append([local(v, i) for i in (8, 6)])
    return encode(np.array(banks))


def early():
    # The four opposite pair differences carry the odd sign of activity.
    odd = probe.path.BASIS
    q = frame().conj().T @ odd
    active = q @ q.conj().T
    axes = probe.path.sky.PAULI
    return encode(
        np.array(
            [
                *(np.kron(np.eye(5), axis) for axis in axes),
                np.kron(active, np.eye(2)),
                np.kron(2 * active - np.eye(5), axes[1]),
            ]
        )
    )


@cache
def prediction():
    effects = survey()
    design = effects[:TRAIN, 1].reshape(-1, 100)
    target = np.vstack((early(), effects[np.array(HELD) - 1, 0].reshape(-1, 100)))
    weights = target @ np.linalg.pinv(design)
    assert np.max(np.linalg.norm(weights @ design - target, axis=1)) < 1e-10
    weights = weights.reshape(len(target), TRAIN, 3, 4)
    return weights, (np.ptp(weights, axis=-1) ** 2).sum(axis=(1, 2)) / N


def forecast(ut_counts):
    """Only disclosed input to the receiver, by stop, axis and outcome."""
    weights, terms = prediction()
    test = np.einsum("hijk,ijk->h", weights, ut_counts / N)
    k = len(SCORES)
    return test[:k], test[k:].reshape(len(HELD), 3, 4), terms


def ensembles():
    """Classical distributions of the six polar preparations and six letters."""
    for j in (0, 1):
        v = np.zeros((6, 6))
        v[j::2, :] = ray.mixture()[j] / 3
        yield ray.NAMES[j], v
    for name, sign in (("agree", 1), ("independent", 0), ("opposed", -1)):
        v = np.zeros((6, 6))
        for j, pol in enumerate((1, -1)):
            dy = np.array([1, 1, -1] * 2)
            v[2 + j] = (1 + pol * sign * dy) * ray.mixture().mean(axis=0) / 2
        yield name, v


@cache
def answers():
    """Generate both apparatus laws separately from the estimator."""
    v = ray.starts()
    step = probe.hardware()[2][True][0]
    results = []
    for _ in range(max(HELD)):
        v = step @ v
        results.append(ray.readout(v))
    return np.array(results)


def readings():
    rng = np.random.default_rng(SEED)
    banks = []
    settings = list(ensembles())
    for name, p in settings:
        law = np.einsum("sl,nslpao->npao", p, answers())
        given = ray.draws(rng, law[:TRAIN, 1], N)
        scores, predicted, terms = forecast(given)
        hy = law[np.array(HELD) - 1, 0]
        observed = ray.draws(rng, hy, N)
        delta = abs(predicted - observed / N)
        # Both differences from truth and from the independent target counts.
        factor = log(4 * len(settings) * len(terms) / FAIL) / 2
        margins = np.sqrt(terms * factor) + 1e-10
        limits = np.sqrt((terms[len(scores) :] + 1 / N) * factor) + 1e-10
        assert (delta.ravel() < limits).all()
        assert (abs(predicted - hy).ravel() < margins[len(scores) :]).all()
        banks.append(
            {
                "programme": name,
                "u_t": given.tolist(),
                "h_y": observed.tolist(),
                "estimates": scores.tolist(),
                "half_width": margins[: len(scores)].tolist(),
                "maximum_error": delta.max().item(),
                "maximum_allowance": limits.max().item(),
            }
        )
    return banks


def report():
    reg = probe.prepare()
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "homes": probe.HOMES,
        "preparation": sha256(ray.OUTPUT.read_bytes()).hexdigest(),
        "seed": SEED,
        "trials_per_bank": N,
        "terminal_stops": TRAIN,
        "held_stops": HELD,
        "axes": ray.AXES,
        "outcomes": ["+", "-", "both", "empty"],
        "scores": SCORES,
        "banks": readings(),
    }


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(report(), separators=(",", ":")) + "\n")
