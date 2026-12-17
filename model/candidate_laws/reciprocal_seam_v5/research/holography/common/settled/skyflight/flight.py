"""Local first delivery. A blinded clock receives only flags and local fair bits."""

import json
from functools import cache
from math import cosh, log, sqrt, tanh
from pathlib import Path

import numpy as np

from ..sky import balls
from ..sky import sky as s

HERE = Path(__file__).resolve().parent
SEED = 202612171225
N = 1 << 16


@cache
def swap(i, j):
    want = list(range(6))
    want[i], want[j] = want[j], want[i]
    return s.product(s.permutation(want))


def aperture(word, marked=False):
    v = s.product(tuple(1 - int(w) for w in word))[:, 2]
    code, yes, no = s.analysis(1, "X")
    source = np.outer(v, v.conj())
    if marked:
        source = np.diag(np.diag(source))
    W = s.product(code)
    out = W @ source @ W.conj().T
    slots = ((0, *yes), (*no, 5))
    readings = []
    for group in slots:
        rho = out.copy()
        hit = []
        for j in group:
            U = swap(0, j)
            rho = U @ rho @ U.conj().T
            hit.append(max(0, float(rho[0, 0].real)))
            rho[0, :] = 0
            rho[:, 0] = 0
            rho = U @ rho @ U.conj().T
        left = np.maximum(0, np.diag(rho).real)
        assert abs(left.sum() + sum(hit) - 1) < 1e-12
        # After a failed round, read position and restore the same stock to A.
        for i in np.flatnonzero(left > 1e-14):
            assert abs(abs(swap(2, i)[2, i]) - 1) < 1e-12
        readings.append(hit)
    assert abs(np.sum(readings) - 1) < 1e-12
    return readings


def new_high(tags, prior):
    return tags > prior, np.maximum(tags, prior)


def bank(slots, rng, n=N, second=None):
    # Whole attempts in chronological order, including the three missed slots.
    live = np.arange(n)
    record = np.zeros(n, np.uint64)
    ticks = np.zeros(n, int)
    misses = np.zeros(n, int)
    ends = np.zeros(3, int)
    edges = np.cumsum(slots)
    while len(live):
        outcome = np.searchsorted(edges, rng.random(len(live)))
        if second is not None:
            passed = outcome < 3
            outcome[passed] = np.searchsorted(
                np.cumsum(second), rng.random(int(passed.sum()))
            )
        ends += np.bincount(outcome, minlength=4)[:3]
        live = live[outcome == 3]
        # A block of 64 independent sharp DB signs at the receiver.
        u = rng.bit_generator.random_raw(len(live))
        old = record[live]
        assert not np.any(old == u)
        event, record[live] = new_high(u, old)
        ticks[live] += event
        misses[live] += 1
    return ticks, misses, ends.tolist()


def trial(word, rng, marked=False):
    slots = aperture(word, marked)
    reports = []
    banks = []
    for hits in slots:
        ticks, misses, ends = bank(hits, rng)
        banks.append((ticks, misses))
        reports.append(
            {
                "hit_per_slot": hits,
                "deliveries": ends,
                "ticks": np.bincount(ticks).tolist(),
                "mean": float(ticks.mean()),
                "misses": int(misses.sum()),
                "first_attempt": int((misses == 0).sum()),
            }
        )
    delta = banks[1][0] - banks[0][0]
    y = float(delta.mean() / 2)
    p, m = (sum(x) for x in slots)
    variance = -log(p * m)
    assert abs(delta.mean() - log(p / m)) < 6 * sqrt(variance / N)
    return {
        "word": word,
        "marked": marked,
        "reports": reports,
        "half_difference": y,
        "sd": sqrt(variance / (4 * N)),
        "observed_difference_variance": float(delta.var()),
        "all_miss_half_difference": float((banks[1][1] - banks[0][1]).mean() / 2),
        "predicted_echo": tanh(y) ** 2,
        "predicted_relative_clock": 1 / cosh(y),
    }


def run():
    raw = s.registration()
    assert abs(abs(s.product((0,))[:2, :2]) ** 2 - 0.5).max() < 1e-13
    # D releases the same neutral to A at its local start.
    assert abs(abs(swap(2, 0)[2, 0]) - 1) < 1e-13
    rng = np.random.default_rng(SEED)
    cases = [trial(w, rng) for w in ("0", "01", "0101001", "0001011")]
    for case in cases:
        h, echo, _ = balls.echo(case["word"])
        theta = 0.5 * log((1 + h) / (1 - h))
        assert abs(case["half_difference"] - theta) < 6 * case["sd"]
        case.update(swap_contrast=h, echo=echo, optical=theta)
    marked = trial("01", rng, True)
    serial = []
    for index in (0, 1):
        first = cases[1]["reports"][index]
        second = cases[2]["reports"][index]
        z, w, _ = bank(first["hit_per_slot"], rng, second=second["hit_per_slot"])
        predicted = first["mean"] + second["mean"]
        serial.append(
            {
                "first_plus_second": predicted,
                "observed": float(z.mean()),
                "misses_per_test": float(w.mean()),
            }
        )
        assert abs(predicted - z.mean()) < 0.05
    return {
        "serial": serial,
        "manifest": raw["manifest"],
        "homes": raw["homes"],
        "seed": SEED,
        "trials": N,
        "cases": cases,
        "marked": marked,
    }


if __name__ == "__main__":
    (HERE / "results.json").write_text(json.dumps(run(), indent=2) + "\n")
