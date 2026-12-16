"""Four deterministic letters on the full five-sign panel, without a lottery."""

import json
from math import log
from pathlib import Path

import numpy as np

from . import exterior_pair as ep
from . import live_bit as live

OUT = Path(__file__).with_suffix(".json")
BINS = (
    (0, 1, 3, 4, 6, 7, 16, 19, 21, 23, 28, 30),
    (2, 5, 10, 14, 15, 17, 18, 20),
    (8, 12, 27, 29),
    (9, 11, 13, 22, 24, 25, 26, 31),
)
TICKETS = (0, 1, 2, 2)


def group(panel):
    return np.stack([panel[list(indices)].sum(axis=0) for indices in BINS])


def certify():
    rows = live.panel()
    assert sorted(i for block in BINS for i in block) == list(range(32))
    masses = np.trace(rows, axis1=1, axis2=2) * 16
    assert np.array_equal(masses, masses.real.round()) and min(masses.real) > 0
    assert sum(masses) == 320
    assert live.best(rows, 1)[0] == 0
    e = group(rows)
    assert np.array_equal(16 * np.trace(e, axis1=1, axis2=2), [160, 80, 40, 40])
    score = e[1] + 2 * (e[2] + e[3])
    assert live.c.exact_rows([32 * score - 9 * live.n.Q]).is_zero()
    return e


def compare(d, e):
    probs = []
    entropies = []
    for t in (ep.LOW, ep.HIGH):
        rho = ep.arm(d, t)
        p = np.einsum("aij,ji->a", e, rho).real
        assert min(p) > 0 and abs(sum(p) - 1) < 1e-12
        probs.append(p)
        entropies.append(-p @ np.log(p))
    score = log(2) * np.dot(TICKETS, probs[1] - probs[0])
    q = float(ep.bounds(d)[1])
    assert abs(score - 9 * log(2) * q / 32) < 1e-12
    return dict(
        low=probs[0].tolist(),
        high=probs[1].tolist(),
        exchange=q,
        blank_score=float(score),
        entropy=float(entropies[1] - entropies[0]),
    )


def report():
    e = certify()
    return dict(
        manifest=json.loads(live.c.INPUTS.read_text())["manifest"],
        order=["23", "45", "12", "34", "56"],
        bins=BINS,
        blank_out_of_320=[160, 80, 40, 40],
        slope_per_Q=9 * log(2) / 32,
        pairs={key: compare(d, e) for key, d in ep.differences().items()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
