"""Launch synchronization from independent terminal occupancy reports at U alone."""

import json
from functools import cache
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import joint_ray as joint
from . import ray_transport as ray

OUT = Path(__file__).with_suffix(".json")
SEED = 202612171521
N = 1 << 28
STOPS, AGES, HELD = 230, 8, 8
ALPHA = 1e-6
# 8 experiments. All candidate-pair scores and T forecasts, for all selections.
LOG = log(2 * AGES * (AGES * (AGES - 1) + AGES * HELD) / ALPHA)
P = joint.probe


def launch(broad=False):
    occ = P.hardware()[0]
    f = np.eye(8) if broad else joint.frame()
    return ((occ[:, :8] @ f)[:, :, None] * occ[:, None, 8:]).reshape(45, -1)


@cache
def measurements(broad=False, joined=True):
    v = launch(broad)
    occ, _, periods, _, _ = P.hardware()
    streams = []
    for _ in range(max(255, STOPS + AGES - 1 + HELD)):
        v = periods[joined][0] @ v
        streams.append([q.conj().T @ q for q in (v[occ[:, 6] == 1], v[occ[:, 7] == 1])])
    return joint.encode(np.array(streams))


def ambiguity():
    """Younger then older. Propagating the latter one list gives the former."""
    v = np.kron([1, 1j, 0, 0, 1, -1j, 0, 0], [1, -1j]) / sqrt(8)
    w = np.kron([1, 0, 0, 0, 0, -1j, 0, 0], [0, 1]) / sqrt(2)
    return np.array([v, w]) @ np.kron(joint.frame().conj(), np.eye(2))


def score(w, tolerance=1e-9):
    return sqrt(LOG * np.dot(w, w) / (2 * N)) + tolerance


@cache
def weights():
    u, t = measurements().transpose(1, 0, 2)
    unit = np.eye(10)
    masks = [joint.encode(unit - np.outer(v, v.conj())) for v in ambiguity()]
    comparisons, forecasts = [], []
    for j in range(AGES):
        a = u[j : j + STOPS]
        weights = t[j + STOPS : j + STOPS + HELD] @ np.linalg.pinv(a)
        assert np.linalg.norm(weights @ a - t[j + STOPS : j + STOPS + HELD]) < 1e-9
        forecasts.append(weights)
        for k in range(j + 1, AGES):
            design = np.hstack((a, u[k : k + STOPS]))
            x, y = masks if k == j + 1 else (joint.encode(unit),) * 2
            # A single contrast is positive for j and negative for k.
            target = np.r_[x, -y]
            w = target @ np.linalg.pinv(design, rcond=1e-10)
            assert np.linalg.norm(w @ design - target) < 1e-9
            comparisons.append((j, k, w, score(w)))
    return comparisons, np.array(forecasts)


def decode(counts):
    trials = counts / N
    comparisons, forecasts = weights()
    candidates = set(range(AGES))
    margins = []
    for j, k, w, width in comparisons:
        sign = w @ trials
        # A wrong age predicts a nonpositive or nonnegative mean, even
        # if the signal contains coherence between active and blank.
        if sign > width:
            candidates.discard(k)
        if sign < -width:
            candidates.discard(j)
        margins.append((j, k, sign, width))
    assert len(candidates) == 1
    age = candidates.pop()
    margin = min(abs(s) - width for j, k, s, width in margins if age in (j, k))
    return age, margin, forecasts[age] @ trials


@cache
def sources():
    """Separate predictive laws, generated from the preparation and free gates."""
    occ, _, periods, _, _ = P.hardware()
    v = ray.starts()
    banks = []
    for _ in range(STOPS + AGES - 1 + HELD):
        v = periods[True][0] @ v
        banks.append((occ[:, 6:8].T @ abs(v) ** 2).reshape(2, 6, 6))
    return np.array(banks)


def report():
    reg = P.prepare()
    rng = np.random.default_rng(SEED)
    settings = list(joint.ensembles())
    readings = []
    for i, age in enumerate(rng.permutation(AGES)):
        name, p = settings[i % len(settings)]
        law = np.einsum("sl,npsl->np", p, sources()[age:])
        u = rng.binomial(N, law[:STOPS, 0])
        chosen, margin, forecast = decode(u)
        t = rng.binomial(N, law[STOPS : STOPS + HELD, 1])
        widths = [score(np.r_[w, -1]) for w in weights()[1][chosen]]
        errors = abs(forecast - t / N)
        assert chosen == age and np.all(errors < widths)
        readings.append(
            {
                "prepared": name,
                "hidden": int(age),
                "inferred": chosen,
                "u_counts": u.tolist(),
                "t_counts": t.tolist(),
                "min_margin": float(margin),
                "max_held_error": float(errors.max()),
                "max_held_bound": max(widths),
            }
        )
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "homes": P.HOMES,
        "seed": SEED,
        "trials": N,
        "stops": STOPS,
        "held": HELD,
        "worst_age_allowance": max(w[-1] for w in weights()[0]),
        "banks": readings,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), separators=(",", ":")) + "\n")
