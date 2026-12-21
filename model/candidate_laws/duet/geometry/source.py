"""Does the source response depend on which part of the same face report is retained?"""

from itertools import combinations, product
import json
from math import exp, log
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")
F = (10, 11, 12, 13, 14)
G = (0, 1, 2, 3, 4)


def exposures(mesh, z):
    pairs = list(combinations(range(20), 2))
    edges = set(map(tuple, mesh.pair.tolist()))
    pos = {pair: i for i, pair in enumerate(pairs)}
    loss = np.zeros((len(pairs), len(pairs)))
    prior = np.zeros((len(pairs), 2))
    for i, (a, b) in enumerate(pairs):
        if (a, b) in edges:
            prior[i] = [1 / 30, (int(a in F and b in F) - int(a in G and b in G)) / 5]
        for source, other in ((a, b), (b, a)):
            for target in range(20):
                if tuple(sorted((source, target))) not in edges:
                    continue
                loss[i, i] += z if other == target else 1
                if other != target:
                    loss[i, pos[tuple(sorted((target, other)))]] -= 1
    np.testing.assert_allclose(loss, loss.T, atol=1e-13, rtol=0)
    np.testing.assert_allclose(prior.sum(axis=0), [1, 0], atol=1e-13, rtol=0)
    # Expected occupation in units of the paid-hop rate, before first reunion.
    visits = np.linalg.solve(loss, prior)
    np.testing.assert_allclose(loss @ visits, prior, atol=1e-13, rtol=0)
    np.testing.assert_allclose(visits[:, 0], 1 / (60 * z), atol=1e-13, rtol=0)
    assert abs(visits[:, 1].sum()) < 1e-12
    return pairs, visits / visits[:, 0].sum()


def entropy_slope(distribution):
    values, derivative = distribution.reshape(2, -1)
    assert min(values) > 0
    np.testing.assert_allclose([values.sum(), derivative.sum()], [1, 0], atol=1e-12, rtol=0)
    return float(-derivative @ np.log(values))


def read(pairs, visits, face, home, p, z):
    words = sorted({tuple(int(h in pair) for h in face) for pair in pairs})
    assert len(words) == 16
    price = np.zeros((2, len(words)))
    inside = np.zeros((2, 6))
    for pair, row in zip(pairs, visits, strict=True):
        price[:, words.index(tuple(int(h in pair) for h in face))] += row
        i, j = pair
        diagonal = i in face and j in face and (j - i) in (2, 3)
        inside[:, 1 + i % 5 if diagonal and j - i == 2 else 1 + j % 5 if diagonal else 0] += row
    np.testing.assert_allclose(inside[0, 1:], 1 / 190, atol=1e-13, rtol=0)
    assert np.ptp(inside[1, 1:]) < 1e-13
    rates = p * z ** np.asarray(words)
    marks = np.asarray(list(product([0, 1], repeat=5)))
    conditional = np.prod(np.where(marks[None, :, :], rates[:, None, :], 1 - rates[:, None, :]), axis=2)
    joint = price[:, :, None] * conditional[None, :, :]
    clocks = joint.sum(axis=1)
    work = price @ (np.sum(words, axis=1) / 2)
    ready = clocks @ marks[:, face.index(home)]
    # A changed meter hides every price from the ready answers.
    uniform_meter = price @ np.tile(conditional[0], (len(words), 1))
    assert abs(entropy_slope(uniform_meter)) < 1e-12
    expected = -2 * p * (1 - z) * work[1] / 5
    assert abs(ready[1] - expected) < 1e-13

    # Check the entropy chain rule without a sum over all 512 joint outcomes.
    def binary(x):
        return -x * log(x) - (1 - x) * log(1 - x)

    noise = 2 * work[1] * (binary(p * z) - binary(p))
    assert abs(entropy_slope(joint) - entropy_slope(price) - noise) < 1e-12
    slopes = dict(
        face_work=work[1],
        ready_probability=ready[1],
        inside_probability=-inside[1, 0],
        coarse_entropy=entropy_slope(inside),
        price_entropy=entropy_slope(price),
        ready_entropy=entropy_slope(clocks),
        joint_entropy=entropy_slope(joint),
        mutual_information=entropy_slope(clocks) - noise,
    )
    return {k: round(float(v), 12) for k, v in slopes.items()}


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    law = d.ExponentialRepair(np.ones(20, int), *d.graph())
    assert F in law.face_homes and G in law.face_homes
    assert d.OFFER_WEIGHTS == (0.65, 0.25, 0.1)
    p = exp(-d.BETA * (3 - d.GAMMA))
    z = exp(-d.BETA / 2)
    pairs, visits = exposures(law.mesh, z)
    plus = read(pairs, visits, F, 13, p, z)
    minus = read(pairs, visits, G, 0, p, z)
    assert all(plus[k] == -minus[k] for k in plus)
    # Independent rational expression for the six-answer projection.
    v = (22668 * z**2 + 33651 * z) / (232522 * z**2 + 601578 * z + 358758)
    assert abs(plus["coarse_entropy"] - v * log(185)) < 1e-12
    assert plus["joint_entropy"] > plus["price_entropy"] > plus["coarse_entropy"] > 0
    assert plus["ready_probability"] < 0 < plus["mutual_information"]
    return dict(
        home13=plus, home0=minus, expected_questions=round(190 / (60 * z * (p * p * z / 600) * 48), 10)
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Duet area test changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
