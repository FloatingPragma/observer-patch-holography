"""Two unlabelled deliveries through the same secret angular setting on World fork 204."""

import json
from functools import cache
from math import ceil, floor, log, sqrt
from pathlib import Path

import numpy as np

from ...research.holography.common.settled.stationprobe import probe

P = probe.path
OUT = Path(__file__).with_suffix(".json")
SEED = 202612171428
N = 1 << 28
PROGRAMS = ("centre", "plus", "minus")
AXES = ((0, 1), (1, 1), (2, 1), (3, 1), (0, 0), (0, 2))
PAIRS = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 1))


def rotation(j, k, dephase):
    # Read in chronological order. All inverses are positive v5 visits.
    q = P.move(0, 2) + P.move(1, 3)
    s = (4, 6)
    post = s * 2 if dephase else (0, 2, 4, 6)
    return s * j + q + s * k + q * 3 + s * (4 - j - k) + post


@cache
def channel():
    occ, gates, periods, _, _ = probe.hardware()
    proj = occ[:, 8] + 2 * occ[:, 9]
    local = gates[8] @ (occ[:, 8, None] * occ[:, :8])
    return proj, periods[True][0] @ local, periods[False][0] @ local


@cache
def inputs():
    return np.hstack([probe.radii.register(name)[0] for name in PROGRAMS])


@cache
def laws():
    """Axis, terminal phase bit, program, input label, then HY result."""
    proj, active, _ = channel()
    rows = []
    for j, k in AXES:
        phases = []
        for bit in (0, 1):
            word = rotation(j, k, bit)
            state = active @ probe.radii.phase.raw(word) @ inputs()
            phases.append(
                np.stack(
                    [(abs(state[proj == i]) ** 2).sum(axis=0) for i in range(4)], axis=1
                )
            )
        rows.append(phases)
    return np.array(rows).reshape((6, 2, 3, 3, 4))


def probabilities(one, first, second, shared):
    a, b = one[:, first], one[:, second]
    if shared:
        return (a.T @ b) / 6
    return np.outer(a.mean(axis=0), b.mean(axis=0))


def angle(c):
    return 3 * (c[3, 3] * c.sum() / (c[3].sum() * c[:, 3].sum()) - 1)


def interval(c):
    # Chernoff with D(a||p) >= (sqrt(a)-sqrt(p))². All 36 proportions.
    h = sqrt(log(72e6) / N)
    first, second, pair = (sqrt(t / N) for t in (c[3].sum(), c[:, 3].sum(), c[3, 3]))
    assert min(first, second, pair) > h
    a, b = [3 * (((pair + e) / ((first - e) * (second - e))) ** 2 - 1) for e in (-h, h)]
    return [floor(a * 1e6) / 1e6, ceil(b * 1e6) / 1e6]


def report():
    reg = probe.prepare()
    rng = np.random.default_rng(SEED)
    runs = []
    for fraction in (1, 0.5):
        w = np.array([fraction / 2, fraction / 2, 1 - fraction])
        one = np.einsum("arsit,i->ast", laws(), w) / 2
        for i, j in PAIRS:
            for shared in (True, False) if (i, j) == (1, 2) else (True,):
                prob = probabilities(one, i, j, shared)
                draws = rng.multinomial(N, prob.ravel().round(13)).reshape(4, 4)
                runs.append(
                    {
                        "active": fraction,
                        "programs": [PROGRAMS[i], PROGRAMS[j]],
                        "shared": shared,
                        "hits": draws.tolist(),
                        "dot": round(float(angle(draws)), 7),
                        "interval": interval(draws),
                    }
                )
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "homes": list(probe.HOMES),
        "seed": SEED,
        "pairs_per_bank": N,
        "order": ["empty", "H", "Y", "both"],
        "banks": runs,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
