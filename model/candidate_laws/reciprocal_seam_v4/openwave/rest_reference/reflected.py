"""Four distant windows with equal energy sums and both momentum sums zero."""

from functools import reduce
from itertools import combinations
import json
from math import asin, sin, sqrt

import numpy as np

from . import equal_energy as e

STARTS = (e.pair.LEFT, e.pair.RIGHT, e.pair.LEFT + 384, e.pair.RIGHT + 384)
ARMS = ((0, 0, 3, 3), (1, 2, 4, 5), (2, 1, 5, 4))


def measure(a, b, step):
    # One or four windows. Only the central analyser row is needed at the end.
    n = len(a)
    assert n == len(b)
    x, y = [reduce(np.kron, v) for v in (a, b)]
    launch = x[:, None] + y[:, None] * e.Z
    norm = (abs(launch) ** 2).sum(axis=0)
    assert min(norm) > 0 and abs(sum(norm) - 8) < 1e-13
    receiver = reduce(np.kron, [step[2]] * n)
    centre = launch[len(x) // 2]
    amplitudes = np.stack([centre, launch[-1], receiver @ launch])
    probabilities = abs(amplitudes) ** 2 / norm
    before, shifted, after = (probabilities * norm) @ e.Z.conj() / 4
    assert abs(abs(after / before) - 1) < 1e-12
    assert abs(abs(shifted / before) - 1) < 1e-12
    return dict(
        norm_squared=norm.tolist(),
        frequencies=probabilities.tolist(),
        visibility=float(min(abs(before), abs(shifted), abs(after))),
        translation=float(np.angle(shifted / before)),
        beat=float(-np.angle(after / before)),
    )


def branch(high, original):
    step = e.pair.gap.inertia.sweep(
        np.eye(5, dtype=complex), [(i,) for i in range(5)], 5
    )
    grid = [*e.MOMENTA, *(-p for p in e.MOMENTA)]
    v = [e.mode(p, high) for p in grid]
    calibration = [measure([np.ones(5) / sqrt(5)], [a], step) for a in v]
    k = [rec["translation"] for rec in calibration]
    np.testing.assert_allclose(k, 2 * np.array(grid), atol=1e-13, rtol=0)
    sums = []
    for arm in ARMS:
        momenta = [2 * sin(k[j] / 2) for j in arm]
        magnitude = sum(sqrt(4 + p * p) for p in momenta)
        assert abs(sum(momenta)) < 1e-13 and abs(magnitude - 2 * sqrt(23)) < 1e-13
        sums.append(
            dict(
                K=sum(k[j] for j in arm),
                P=sum(momenta),
                magnitude=magnitude,
                angle=sum(calibration[j]["beat"] for j in arm),
            )
        )
    a, b, swapped = [[v[j] for j in arm] for arm in ARMS]
    signal = measure(a, b, step)
    control = measure(b, swapped, step)
    assert abs(signal["beat"] - 2 * original["signal"]["relative_phase"]) < 1e-12
    assert abs(signal["beat"] - sums[1]["angle"] + sums[0]["angle"]) < 1e-12
    assert abs(signal["beat"]) > 0.5448 and abs(control["beat"]) < 1e-12
    return dict(calibration=calibration, totals=sums, signal=signal, control=control)


def read(mounted=False):
    source = e.read(mounted)
    doc = json.loads((e.pair.gap.guide.HERE / "guide.json").read_bytes())
    alignment, parity = e.pair.gap.inertia.align(doc["priorities"])
    length = len(doc["source_offsets"])
    reach = 2 * len(alignment) + doc["schedule"]["sweep_counts"]
    assert parity == 0 and reach == 87
    assert all(i % 2 == 0 and reach < i < length - 5 - reach for i in STARTS)
    assert min(abs(i - j) for i, j in combinations(STARTS, 2)) - 4 > 2 * reach + 1
    trials = {key: branch(key == "upper", source[key]) for key in ("lower", "upper")}
    visibility = min(
        row[k]["visibility"] for row in trials.values() for k in ("signal", "control")
    )
    eps, eta = source["probability_error"], source["norm_squared_error"]
    error = 2 * asin((2 * eps + eta) / visibility)
    assert error < 0.052
    return dict(
        release=source["release"],
        manifest_sha256=source["manifest_sha256"],
        guide_sha256=source["guide_sha256"],
        starts=list(STARTS),
        reach=reach,
        holders=[doc["source_offsets"][j : j + 5] for j in STARTS],
        probability_error=eps,
        norm_squared_error=eta,
        phase_error=error,
        **trials,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
