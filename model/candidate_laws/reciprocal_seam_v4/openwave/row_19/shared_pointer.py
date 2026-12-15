"""Two local pointers, one shared report, a held terminal source comparison."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ..row_26 import joint_regions as regions, mechanical_wall as wall, one_visit

OUT = Path(__file__).with_suffix(".json")
PAIRS = list(combinations(range(6), 2))
STOPS = (0, 1, 3)
UNIT = 10**9
BASIS_EFFECT = (
    sum(
        np.outer(y, y.conj())
        for b in one_visit.bases()
        for x in b.T
        for y in (np.kron(x, x),)
    )
    / 4
)


def pointer(rho, words, pair, sign, coherent=True):
    """Local modular additions followed by both sharp pointer readouts."""
    i, j = pair
    x, y = words[i], words[j]
    flag = (x + sign * y) % 3
    summed = np.bincount(flag, weights=rho.diagonal().real, minlength=3)
    joint = summed[np.add.outer(np.arange(3), np.arange(3)) % 3] / 3
    tag = flag if coherent else 3 * x + y
    return joint, rho * (tag[:, None] == tag[None, :])


def terminal(rho):
    trials = []
    for t in range(4):
        if t in STOPS:
            trials.append(
                [
                    np.vdot(BASIS_EFFECT, regions.marginal(rho, (j, j + 1))).real
                    for j in range(5)
                ]
            )
        if t == 3:
            break
        order = wall.A if t % 2 == 0 else wall.B
        rho = wall.turn(wall.turn(rho, order).conj().T, order).conj().T
    return np.array(trials)


def score(freq):
    x, y, w = 1 - 2 * freq
    return (
        2 * (x[0] + x[4] + w[0] + w[4])
        + x[1]
        + x[3]
        + y[0]
        + y[4]
        + 2 * y[2]
        + w[1]
        + w[3]
    )


def pack(values):
    y = np.asarray(values) * UNIT
    assert np.max(abs(y - np.rint(y))) < 0.4999
    return np.rint(y).astype(int).tolist()


def read(pair, rho):
    trials = []
    for sign in (1, -1):
        answers, post = pointer(rho, wall.WORDS, pair, sign)
        freq = terminal(post)
        triples = [
            regions.frequencies(regions.marginal(post, (j, j + 1, j + 2)), 3)
            for j in range(4)
        ]
        trials.append(
            dict(
                pointer=pack(answers),
                matches=pack(freq),
                triple_sectors=pack(triples),
                total_score=pack(score(freq)),
            )
        )
    return dict(sites=list(pair), sum=trials[0], difference=trials[1])


def report():
    rho = regions.prepare(6)
    return dict(
        chart=json.loads(regions.OUT.read_bytes())["chart"],
        denominator=UNIT,
        stops=list(STOPS),
        trials=[read(pair, rho) for pair in PAIRS],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
