"""Synchronize U by separating convex sets of seven-bit laws, withholding T."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from . import visit_strings as tape

OUT = Path(__file__).with_suffix(".json")
SEED, SCALE = 202612171536, 10**6
PAIRS = tuple(combinations(range(8), 2))
SIZES = {5: 2**15, 36: 2**19}
home = tape.home


def panel(size):
    """Row order follows joint_ray for five programmes, ray_transport for 36."""
    if size == 5:
        return np.array([p.ravel() for _, p in home.joint.ensembles()])
    assert size == 36
    return np.eye(36)


def tables():
    """Each row is one launch law in order of binary string, oldest bit first."""
    u = []
    for j in range(8):
        v = tape.paths(home.ray.starts(), j)
        u.append((abs(v) ** 2).sum(axis=1).T)
    return np.array(u), home.sources()[:16, 1].reshape(16, 36)


def split(a, b):
    """One bounded score. Maximize minimum mean in a minus maximum in b."""
    n, k = a.shape
    z = np.zeros((n, 1))
    e = np.ones_like(z)
    lp = linprog(
        np.r_[np.zeros(k), -1, 1],
        A_ub=np.r_[np.c_[-a, e, z], np.c_[b, z, -e]],
        b_ub=np.zeros(2 * n),
        bounds=(0, 1),
    )
    assert lp.success
    w = np.rint(SCALE * lp.x[:k]).astype(int)
    cut = round((min(a @ w) + max(b @ w)) / 2)
    assert min(min(a @ w) - cut, cut - max(b @ w)) > 0
    return [cut, *w.tolist()]


def forecast(a, y):
    """A score for the held frequency, minimizing range before rounding."""
    n, k = a.shape
    lp = linprog(
        np.r_[np.zeros(k + 1), 1],
        A_ub=np.c_[np.eye(k), np.zeros(k), -np.ones(k)],
        b_ub=np.zeros(k),
        A_eq=np.c_[a, np.ones(n), np.zeros(n)],
        b_eq=y,
        bounds=[(0, None)] * k + [(None, None), (0, None)],
    )
    assert lp.success
    w = np.rint(SCALE * (lp.x[:k] + lp.x[-2])).astype(int)
    assert max(abs(a @ w - SCALE * y)) < 1
    return w.tolist()


def read(counts, scores, held):
    """Each age duel retains the winner. Abstain in case of a cycle or tie at the top."""
    n = int(counts.sum())
    possible = set(range(8))
    for (i, j), (cut, *w) in zip(PAIRS, scores, strict=True):
        delta = int(counts @ w) - n * cut
        if delta >= 0:
            possible.discard(j)
        if delta <= 0:
            possible.discard(i)
    if len(possible) != 1:
        return None
    age = possible.pop()
    w = np.array(held[age])
    estimate = w @ counts / (SCALE * n)
    allowance = (
        np.sqrt(21 * (1 + (np.ptp(w, axis=1) / SCALE) ** 2) / (2 * n)) + 1 / SCALE
    )
    return age, estimate, allowance


def report():
    reg = home.P.prepare()
    rng = np.random.default_rng(SEED)
    laws, remote = tables()
    runs = []
    for size, n in SIZES.items():
        a, target = panel(size) @ laws, remote @ panel(size).T
        scores = [split(a[i], a[j]) for i, j in PAIRS]
        held = [[forecast(a[j], target[t]) for t in (1, j + 8)] for j in range(8)]
        banks = []
        sharp = list(range(5)) if size == 5 else [2, 21, 5, 18]
        for r, j in enumerate(rng.permutation(8).tolist()):
            mix = (
                np.eye(size, dtype=int)[sharp[r]]
                if r < len(sharp)
                else rng.integers(1, 5, size)
            )
            law = mix @ a[j]
            counts = rng.multinomial(n, law / law.sum())
            age, estimate, width = read(counts, scores, held)
            t = rng.binomial(n, target[[1, j + 8]] @ mix / mix.sum())
            assert age == j and np.all(abs(estimate - t / n) < width)
            banks.append(
                {
                    "weights": mix.tolist(),
                    "missed": j,
                    "u_strings": counts.tolist(),
                    "inferred": age,
                    "t_hits": t.tolist(),
                    "predicted": estimate.tolist(),
                    "allowance": width.tolist(),
                }
            )
        runs.append(
            {
                "vertices": size,
                "trials": n,
                "scores": scores,
                "held": held,
                "banks": banks,
            }
        )
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "homes": home.P.HOMES,
        "seed": SEED,
        "scale": SCALE,
        "visits": list(range(2, 9)),
        "runs": runs,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), separators=(",", ":")) + "\n")
