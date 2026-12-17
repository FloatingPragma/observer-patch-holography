"""Recover the route meetings from terminal probabilities alone.

The exact receiver gets 21 labelled settings on the cube. The alternative
receiver uses 15 pair experiments, each with 512 simulated binary results.
Neither decoder is passed a circuit or a graph. Both are conditional on
the relative-frame and calibration hypotheses of the paper.
"""

import json
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import exp, log, pi, prod

import numpy as np
from colour_probe import shared_rotation
from colour_returns import CUBE, histories, plus


@lru_cache(None)
def phase(j):
    """Exact cos and sin of j times 2 atan(1/48)."""
    if j == 0:
        return F(1), F(0)
    if j < 0:
        c, s = phase(-j)
        return c, -s
    a, b = phase(j - 1)
    return (2303 * a - 96 * b) / 2305, (96 * a + 2303 * b) / 2305


def terminal(faces, setting):
    value = F(0)
    for j, k, w in histories(faces, setting, (1,) * (len(faces) - 1)):
        c, s = phase(j)
        value += w * (c, -s, -c, s)[k % 4]
    return value


def experiments(n):
    origin = tuple(1 + 3 * i for i in range(n))
    yield origin
    for i in range(n - 1):
        yield shift(origin, i, -1)
        yield shift(origin, i)
        for j in range(i + 1, n - 1):
            yield shift(shift(origin, i), j)


def shift(x, i, offset=1):
    return (*x[:i], x[i] + offset, *x[i + 1 :])


def wave(i, row, times):
    steps = sum(k * (times[j] - times[i]) for j, k in enumerate(row, i + 1))
    return phase(steps)[1]


def infer(records, n, limit, epsilon=F(0)):
    """Read upper-triangular incidence rows in time order.

    Each ratio cancels the unknown prefactor and all later neighbours.
    Test all rows consistent with the perimeter bound. Report ambiguity
    if a second row could survive the absolute error on each signed mean.
    """
    x = next(experiments(n))
    if n < 2 or limit < 1 or (3 * (n - 1) + 2) * limit > 75 or epsilon < 0:
        raise ValueError("Choose a finer calibrated tick or valid bounds")
    if records[x] <= epsilon:
        raise ValueError("Need a resolved order with a later neighbour at every pulse")
    rows = []
    separation = F(1)
    for i in range(n - 1):
        probes = [(x, shift(x, i)), (x, shift(x, i, -1))]
        probes.extend((shift(x, j), shift(shift(x, j), i)) for j in range(i + 1, n - 1))
        keep = []
        previous = [
            prod(wave(k, row, b) / wave(k, row, a) for k, row in enumerate(rows))
            for a, b in probes
        ]
        for row in product(range(limit + 1), repeat=n - i - 1):
            if not 1 <= sum(row) <= limit:
                continue
            if sum(r[i - k - 1] for k, r in enumerate(rows)) + sum(row) > limit:
                continue
            residual = F(0)
            for (a, b), known in zip(probes, previous, strict=True):
                ratio = known * wave(i, row, b) / wave(i, row, a)
                residual = max(
                    residual, abs(records[b] - ratio * records[a]) / (1 + ratio)
                )
            if residual <= epsilon:
                keep.append(row)
            else:
                separation = min(separation, residual)
        if len(keep) != 1:
            raise ValueError(f"At face {i}, {len(keep)} incidence rows survive")
        rows.append(keep[0])
    if sum(row[-1] for row in rows) > limit:
        raise ValueError("Excess perimeter at the detector")
    scale = records[x] / prod(wave(i, r, x) for i, r in enumerate(rows))
    return rows, scale, separation


def matrix(rows):
    n = len(rows) + 1
    result = [[0] * n for _ in range(n)]
    for i, row in enumerate(rows):
        for j, val in enumerate(row, i + 1):
            result[i][j] = result[j][i] = val
    return result


def held_out(adjacency, scale, times):
    """Predict a new order in pi/8 units when all maxima are exact."""
    value = scale
    for i, row in enumerate(adjacency[:-1]):
        theta = (
            sum(count * max(times[j] - times[i], 0) for j, count in enumerate(row)) % 16
        )
        if theta == 0 or theta == 8:
            return F(1, 2)
        if theta not in (4, 12):
            raise ValueError("Choose multiples of pi/2 for this prediction")
        if theta == 12:
            value = -value
    return (1 + value) / 2


def advance(p_empty, p_fundamental, modular_interval):
    """Use per-vector weights. Common normalization cancels."""
    if not 0 < p_fundamental < p_empty or modular_interval >= 0:
        raise ValueError("Need a resolved ordered line and forward modular advance")
    return -modular_interval * log(p_empty / p_fundamental)


def pair_records(faces, seed, shots, phase_interval):
    """Simulate overlaps after one common electric advance on each pair.

    The physical input is a product of characters. Each route pair in
    this test has at most one common link and has a private link per face.
    """
    rng = np.random.default_rng(seed)
    words = {}
    for i, j in combinations(range(len(faces)), 2):
        shared = [(a, b) for a in faces[i] for b in faces[j] if abs(a) == abs(b)]
        if len(shared) > 1:
            raise ValueError("Multiple shared edges")
        prob = 1.0
        if shared:
            a, b = shared[0]
            rotation = shared_rotation(a < 0, b < 0, phase_interval)
            prob = float(abs(np.trace(rotation) / 9) ** 2)
        words[i, j] = "".join("1" if bit else "0" for bit in rng.random(shots) < prob)
    return words


def pair_decode(counts, n, shots, systematic=0.0):
    """Classify the nearest of three predicted readings. No link labels enter."""
    if shots <= 0 or not 0 <= systematic < 11 / 81:
        raise ValueError("Insufficient control of comparison errors")
    modes = [F(1, 3), F(49, 81), F(1)]
    result = [[0] * n for _ in range(n)]
    for i, j in combinations(range(n), 2):
        p = F(counts[i, j], shots)
        if not 0 <= p <= 1:
            raise ValueError("Count outside the trial")
        winner = min(modes, key=lambda q: abs(p - q))
        result[i][j] = result[j][i] = int(winner != 1)
    risk = n * (n - 1) * exp(-2 * shots * (11 / 81 - systematic) ** 2)
    return result, min(1.0, risk)


def report():
    faces = CUBE
    n = len(faces)
    records = {x: terminal(faces, x) for x in experiments(n)}
    rows, scale, sep = infer(records, n, 4)
    graph = matrix(rows)
    shots = 512
    seed = 7304
    # Simulated faithful reference weights proportional to 3^(-C/C_F).
    # The advance between preparation and readout is local to observer 10.
    interval = -4 * pi / (9 * log(3))
    words = pair_records(faces, seed, shots, advance(3, 1, interval))
    counts = {pair: word.count("1") for pair, word in words.items()}
    second, risk = pair_decode(counts, n, shots)
    if second != graph:
        raise AssertionError("Receivers disagree")
    times = (0, 1, 1, 1, 1, 5)
    check = plus(faces, times, (1,) * (n - 1))
    first_prediction = held_out(graph, scale, times)
    second_prediction = held_out(second, F(1, 18) ** (n - 1), times)
    if check != first_prediction or check != second_prediction:
        raise AssertionError("Terminal comparison failed")
    return {
        "domain": "Programmed SU(3) comparison on a closed orientable surface. Synthetic trials, no archived clicks.",
        "observer_1": {
            "clock": "Exact settings only. Reference weights proportional to 2^(-C/C_F). A written calibration step of -2 atan(1/48)/log(2) advances fundamental phase by 2 atan(1/48).",
            "perimeter_bound": 4,
            "signed_means": [{"ticks": x, "mean": str(v)} for x, v in records.items()],
            "smallest_exclusion_residual": float(sep),
            "prefactor": str(scale),
            "incidences": graph,
            "prediction": str(first_prediction),
        },
        "observer_10": {
            "assumptions": "Sphere, simple dual graph, one private link per member of a pair. Ideal apparatus.",
            "clock": "Simulated reference weights proportional to 3^(-C/C_F). Each trial starts with a preparation write, then the next write holds the return bit. No common origin between trials.",
            "modular_interval": interval,
            "phase": "4 pi/9",
            "seed": seed,
            "trials_per_pair": shots,
            "simulated_returns": [
                {"pair": [i, j], "count": c, "bits": words[i, j]}
                for (i, j), c in counts.items()
            ],
            "family_error_bound": risk,
            "incidences": second,
            "prediction": str(second_prediction),
        },
        "terminal_check": {
            "times_in_pi_over_8": times,
            "independent_contraction": str(check),
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
