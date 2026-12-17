"""One occupancy tape per release at U. Reserve unmonitored T stops."""

import json
from functools import cache
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import one_home as home

OUT = Path(__file__).with_suffix(".json")
SEED, N = 202612171527, 2**36
AGES, BITS = 8, 7
# Each bank tests 28 pairs of origins and two T readings at every possible origin.
FACTOR = log(2 * AGES * (28 + 2 * AGES) / 1e-6) / (2 * N)


def paths(v, age=0, bits=BITS):
    """Miss=0, hit=1, oldest bit first. Count CU after UT, leave visit 1 unread."""
    occ, _, periods, _, _ = home.P.hardware()
    hit = occ[:, 6, None]
    step = periods[True][0]
    v = (np.linalg.matrix_power(step, age + 1) @ v)[None]
    for _ in range(bits):
        v = step @ v
        v = np.stack([v * (1 - hit), v * hit], axis=1).reshape(-1, 45, v.shape[-1])
    return v


def same_block():
    """Select odd-odd and even-even coordinates in the calibrated delivery frame."""
    active = home.joint.early()[3]
    odd = active[:10] > 0.5
    assert (
        np.linalg.norm(active - home.joint.encode(np.diag(odd.astype(float)))) < 1e-12
    )
    i, j = np.triu_indices(10, 1)
    return np.r_[np.ones(10, dtype=bool), odd[i] == odd[j], odd[i] == odd[j]]


def fit(design, target):
    weights = target @ np.linalg.pinv(design)
    assert np.linalg.norm(weights @ design - target) < 1e-9
    return weights


@cache
def calibration():
    keep = same_block()
    unit = home.joint.encode(np.eye(10))[keep]
    designs, comparisons, predictions = [], [], []
    for j in range(AGES):
        v = paths(home.launch(), j)
        a = home.joint.encode(v.conj().transpose(0, 2, 1) @ v)[:, keep]
        # New copies with no U tape. T at stop two from release and one past U's tape.
        target = home.measurements()[[1, j + BITS + 1], 1][:, keep]
        predictions.append(fit(a, target))
        for i, b in enumerate(designs):
            w = fit(np.hstack([b, a]), np.r_[unit, -unit])
            comparisons.append((i, j, w, sqrt(FACTOR) * np.ptp(w) + 1e-9))
        designs.append(a)
    return comparisons, np.array(predictions)


def decode(counts):
    """Use the string histogram alone. Abstain unless every rival is excluded."""
    freq = counts / N
    candidates = set(range(AGES))
    comparisons, predictions = calibration()
    for i, j, w, width in comparisons:
        score = w @ freq
        if score > width:
            candidates.discard(j)
        if score < -width:
            candidates.discard(i)
    if len(candidates) != 1:
        return None
    age = candidates.pop()
    w = predictions[age]
    widths = np.sqrt(FACTOR * (np.ptp(w, axis=1) ** 2 + 1)) + 1e-9
    return age, w @ freq, widths


def report():
    reg = home.P.prepare()
    rng = np.random.default_rng(SEED)
    settings = list(home.joint.ensembles())
    banks = []
    for n, j in enumerate(rng.permutation(AGES).tolist()):
        name, p = settings[n % len(settings)]
        # Propagate actual polar and delivery commands, independently of the decoder.
        v = paths(home.ray.starts(), j)
        law = (abs(v) ** 2).sum(axis=1) @ p.ravel()
        assert abs(law.sum() - 1) < 1e-12
        counts = rng.multinomial(N, law / law.sum())
        age, forecast, widths = decode(counts)
        held = np.einsum("sl,nsl->n", p, home.sources()[[1, j + BITS + 1], 1])
        t = rng.binomial(N, held)
        assert age == j and np.all(abs(forecast - t / N) < widths)
        banks.append(
            {
                "prepared": name,
                "missed": j,
                "inferred": age,
                "u_strings": counts.tolist(),
                "t_hits": t.tolist(),
                "predicted": forecast.tolist(),
                "allowance": widths.tolist(),
            }
        )
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "homes": home.P.HOMES,
        "seed": SEED,
        "trials": N,
        "visits": list(range(2, BITS + 2)),
        "max_offset_allowance": max(float(r[-1]) for r in calibration()[0]),
        "banks": banks,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), separators=(",", ":")) + "\n")
