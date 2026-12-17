"""Recover the neutral exchange offset on the archived D branch using only charge arrivals."""

import json
from itertools import product
from math import asin, atan2, log, sqrt

import numpy as np
from scipy.linalg import expm

from . import experiment as e


def design(observer, g, alpha):
    """Symbolically count the possible powers of the unknown neutral retention phase."""
    f = e.panel(3)
    schedule = (*f.layers, *f.layers[:2])
    # At the final stop a disjoint gate on the other arm commutes with the
    # question. Keep the diagonal fields, omit that one swap in the prediction.
    if observer in (2, 3):
        schedule += ((3 if observer == 2 else 2,),)
    series = np.zeros((len(f.words), len(schedule) + 1), complex)
    series[0, 0] = 1
    support = np.array(abs(series) > 0)
    base = list(e.generators(f, g, alpha, "neutral", schedule))
    for gate, layer in zip(base, schedule, strict=True):
        series = gate @ series
        # Keep stay and swap separately, even if their combined amplitude cancels.
        for edge in layer:
            support = support | support[f.swaps[edge]]
        for i, w in enumerate(f.words):
            n = sum(
                int({w[f.owners.index(h)] for h in f.edges[k]} == {0, 4}) for k in layer
            )
            assert n <= 1
            if n:
                series[i] = np.roll(series[i], 1)
                support[i] = np.roll(support[i], 1)
        assert np.max(abs(series[~support]), initial=0.0) < 1e-13
    h = f.owners.index(e.fork.HOMES[observer])
    yes = np.array([w[h] == 5 for w in f.words])
    rows = series[yes]
    powers = [np.flatnonzero(r).tolist() for r in support[yes] if r.any()]
    assert max(r[-1] - r[0] for r in powers) <= 1
    v = np.vdot(rows[:, :-1], rows[:, 1:])
    return [np.linalg.norm(rows) ** 2, 2 * v.real, 2 * v.imag], powers


def detector(observer, mark=False):
    f = e.panel(3)
    v = f.launch()
    for step in range(5 if observer == 1 else 6):
        u = expm(-1j * f._generator(f.layers[step % 3]))
        v = (abs(u) ** 2) @ v if mark else u @ v
    i = f.owners.index(e.fork.HOMES[observer])
    hit = [w[i] == 5 for w in f.words]
    return float(v[hit].real.sum()) if mark else float(np.linalg.norm(v[hit]) ** 2)


def run():
    e.fork.registration()
    e.fork.primary()
    _, g, a = e.t.calibrate()
    coeff, powers = zip(*(design(i, g, a) for i in [1, 2, 3]), strict=True)
    H = np.array(coeff)
    read = np.array([detector(i) for i in [1, 2, 3]])
    blind = np.array([detector(i, True) for i in [1, 2, 3]])
    M = H[:2, 1:]
    inv = np.linalg.inv(M)
    pred = H[2, 1:] @ inv
    assert abs(np.linalg.det(M)) > 0.003
    phase = inv @ (read[:2] - H[:2, 0])
    assert abs(atan2(*phase[::-1]) - g) < 2e-13
    assert abs(H[2, 0] + H[2, 1:] @ phase - read[2]) < 2e-13
    rng = np.random.default_rng(e.SEED + 1)
    counts = rng.binomial(e.SHOTS, read)
    p = counts / e.SHOTS
    eps = sqrt(log(6e6) / (2 * e.SHOTS))
    estimate = inv @ (p[:2] - H[:2, 0])
    err = asin(max(np.linalg.norm(inv @ q) for q in product([-eps, eps], repeat=2)))
    assert abs(atan2(*estimate[::-1]) - g) < err
    forecast = H[2, 0] + pred @ (p[:2] - H[:2, 0])
    tol = (1 + sum(abs(pred))) * eps
    assert abs(forecast - p[2]) < tol
    return {
        "manifest": e.fork.archive.stream.PIN,
        "sites_BCD": e.fork.HOMES[1:4],
        "visits": [3, 2, 2],
        "powers": powers,
        "coefficients": H.tolist(),
        "det": np.linalg.det(M),
        "phase_exact": phase.tolist(),
        "exact": read.tolist(),
        "zero_offset": (H[:, 0] + H[:, 1]).tolist(),
        "sharp": blind.tolist(),
        "seed": e.SEED + 1,
        "shots": e.SHOTS,
        "counts": counts.tolist(),
        "estimated_angle": atan2(*estimate[::-1]),
        "angle_bound": err,
        "forecast_D": forecast,
        "D_measurement": p[2],
        "D_tolerance": tol,
        "D_weights_BC": pred.tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
