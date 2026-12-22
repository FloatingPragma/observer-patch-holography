"""Independent samples of the receiver-6 marginal with the third double at 13."""

from copy import deepcopy
import json
from math import exp, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import event
from .second_question import opening

RECEIPT = Path(__file__).with_suffix(".json")
N = 49152


def draw(phase, seed):
    rng = np.random.default_rng(seed)
    sim = opening(6, 13, 1, opposite=True)
    sim.hands[0] = np.array([0, 1, phase, 0, 0]) / np.sqrt(2)
    offers = [event(sim, (0, 6), i) for i in (0, 1)]
    counts = np.zeros((2, 2, 2), int)
    labels = np.zeros((2, 3, 5), int)
    for _ in range(N):
        address = int(rng.integers(165))
        if address >= 26:
            continue
        bit = address // 13
        row, readings = deepcopy(sim).compare(offers[bit], rng)
        a, b = [int(r["answer"] == "ready") for r in readings[:2]]
        counts[bit, a, b] += 1
        if row["outcome"] == "waiting":
            assert a * b == 0
            continue
        assert row["outcome"] == "strict" and row["after"]["load"] == [1, 1]
        assert row["after"]["reserve2"] == [7, 7]
        assert readings[3]["kind"] == "work" and readings[5]["kind"] == "phase"
        assert readings[3]["home"] == readings[5]["home"] == 6
        k = (0, 1, 3).index(readings[3]["answer"])
        labels[bit, k, readings[5]["answer"]] += 1
    assert np.array_equal(counts[:, 1, 1], labels.sum(axis=(1, 2)))
    return dict(
        seed=seed, trials=N, missed_address=N-int(counts.sum()), readiness=counts.tolist(),
        work_phase=labels.tolist(), released=int(labels.sum()), work_one=int(labels[:, 1].sum()),
    )


def summarize(arms):
    a, b = [arm["work_one"] / N for arm in arms]
    return dict(arms=arms, difference=a-b, standard_error=sqrt((a*(1-a) + b*(1-b)) / N))


def collect():
    return summarize([draw(1j, 202621901), draw(-1j, 202621902)])


def infer_clock(arms):
    """Sampling error includes the covariance of payment and label counts."""
    p = exp(-3 * law.BETA)
    g, m, d = [exp((score - 3.5) * law.BETA) for score in (0, 1, law.GAMMA)]
    assert m * m < g * d
    b = (m - (g + d) / 2) / law.STRENGTH
    a = (g + d) / 2 - p - (1 - law.STRENGTH) * b / 3
    means = []
    variance = 0.0
    for arm in arms:
        n = arm["trials"]
        h, w = arm["released"] / n, arm["work_one"] / n
        shift = a * h + b * w
        means.append(p + shift)
        variance += (a * a * h + (2 * a * b + b * b) * w - shift**2) / n
    return dict(ready=means, difference=means[0]-means[1], standard_error=sqrt(variance))


def verify():
    result = json.loads(RECEIPT.read_text())
    for arm in result["arms"]:
        labels = np.array(arm["work_phase"])
        counts = np.array(arm["readiness"])
        assert arm["trials"] == N == int(counts.sum()) + arm["missed_address"]
        assert np.array_equal(counts[:, 1, 1], labels.sum(axis=(1, 2)))
        assert int(labels.sum()) == arm["released"]
        assert int(labels[:, 1].sum()) == arm["work_one"]
    assert summarize(result["arms"]) == result
    return result


if __name__ == "__main__":
    if collect() != verify():
        raise ValueError("Receiver sample changed")
    print("Both receiver samples reproduced")
    print(infer_clock(verify()["arms"]))
