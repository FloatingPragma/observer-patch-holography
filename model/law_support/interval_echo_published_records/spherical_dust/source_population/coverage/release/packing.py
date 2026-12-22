"""Global calorimetry with many independent native publications on the same board."""

import argparse
from collections import Counter
from fractions import Fraction as Q
import json
import math

import numpy as np

from . import transport as tr

SHOTS = 2**16
SEED = 19072031


def layout(car):
    used = set()
    digits = []
    for a, b in car.external:
        if a // 12 in used or b // 12 in used:
            continue
        used.update((a // 12, b // 12))
        row = []
        for port in (a, b):
            a0, b0 = sorted(u for u in car.neighbours[port] if u // 12 == port // 12)[
                :2
            ]
            row.append([port, a0, b0])
        digits.append(row)
    return digits


def encoded(digits, reverse):
    labels = {}
    for pair, d in enumerate(digits):
        for bit, rails in enumerate(d):
            for j, port in enumerate(rails[:2]):
                labels[port] = (pair, bit, j ^ (bit == 1 and reverse))
    return labels


def mismatch(a, b, d):
    if a is None and b is None:
        return Q(0)
    if a is None or b is None:
        return Q(1, 2)
    pa, ba, va = a
    pb, bb, vb = b
    if pa != pb:
        return Q(1, 2)
    if ba == bb:
        assert va != vb
        return Q(1)
    return Q(1, 2) + (2 * d if va != vb else -2 * d)


def expected(car, labels, d):
    seams = sum(mismatch(labels.get(a), labels.get(b), d) for a, b in car.seams)
    outside = sum(6 - int(car.degree[p]) for p in labels) / Q(2)
    return Q(65, 2) * seams + 32 * outside


def cohorts(car, digits, reverse, d, seed):
    rng = np.random.default_rng(seed)
    ps = [float(Q(1, 4) + s * d) for s in (1, -1, -1, 1)]
    n = len(digits)
    labs = encoded(digits, reverse)
    active = sorted(labs)
    edges = [e for e in car.seams if e[0] in labs or e[1] in labs]
    active_index = {p: i for i, p in enumerate(active)}
    guard = len(active)
    lo, hi = np.asarray(
        [(active_index.get(a, guard), active_index.get(b, guard)) for a, b in edges]
    ).T
    schedules = []
    for p in active:
        group, bit, pol = labs[p]
        schedules.append((group, bit, 1 - pol))
    group, bit, value = np.asarray(schedules).T
    defect = 6 - car.degree[active]
    onsite_total = unlike_total = odd_total = 0
    # A complete ordinary load census and a fresh randomly addressed swap
    # measurement on a replica determine native energy. For a sharp word
    # an unlike seam has equal symmetric and antisymmetric frequencies.
    word_counts = np.zeros(4, dtype=np.int64)
    all_both = Counter()
    sum_energy = 0.0
    sq_energy = 0.0
    for _ in range(SHOTS // 512):
        words = rng.choice(4, size=(512, n), p=ps)
        word_counts += np.bincount(words.ravel(), minlength=4)
        for order in (3, 4, 5):
            all_both[order] += int((words[:, :order] == 3).all(axis=1).sum())
        loads = np.zeros((512, len(active) + 1), dtype=bool)
        loads[:, :-1] = ((words[:, group] >> (1 - bit)) & 1) == value
        assert np.all(loads.sum(axis=1) == 2 * n)
        unlike = (loads[:, lo] != loads[:, hi]).sum(axis=1)
        weights = loads[:, :-1] @ defect
        # Independent parity probes on replicas of the recorded sharp assembly.
        odd = rng.binomial(unlike, 0.5)
        energy = 32 * (weights + unlike) + odd
        sum_energy += float(energy.sum())
        sq_energy += float((energy**2).sum())
        onsite_total += int(weights.sum())
        unlike_total += int(unlike.sum())
        odd_total += int(odd.sum())
    return dict(
        word_counts=word_counts.tolist(),
        all_first_words_double={str(k): v for k, v in all_both.items()},
        onsite=onsite_total,
        unlike=unlike_total,
        odd=odd_total,
        energy=sum_energy / SHOTS,
        energy_square_sum=int(sq_energy),
    )


def run(write):
    car = tr.federation(1)
    digits = layout(car)
    rows = {}
    for reverse in (False, True):
        labels = encoded(digits, reverse)
        means = [expected(car, labels, d) for d in (Q(0), Q(51, 1024))]
        assert abs(means[1] - means[0]) <= Q(4, 3) * Q(51, 1024) * means[0]
        assert abs(means[1] - means[0]) == Q(65 * 51, 1024) * len(digits)
        arms = {}
        for i, d in enumerate((Q(0), Q(51, 1024))):
            stats = cohorts(car, digits, reverse, d, SEED + 2 * reverse + i)
            # Bounded differences on independent source words and the fresh
            # parity coins give simultaneous 99% intervals for the four means.
            lipschitz = []
            for pair in digits:
                ports = {v for digit in pair for v in digit[:2]}
                count = sum(a in ports or b in ports for a, b in car.seams)
                lipschitz.append(
                    33 * count + 32 * sum(6 - int(car.degree[v]) for v in ports)
                )
            active_edges = sum(a in labels or b in labels for a, b in car.seams)
            variance_proxy = sum(x * x for x in lipschitz) + active_edges
            interval = math.sqrt(math.log(800) * variance_proxy / (2 * SHOTS))
            stats["simultaneous_mean_halfwidth"] = interval
            assert abs(stats["energy"] - float(means[i])) <= interval
            assert sum(stats["word_counts"]) == SHOTS * len(digits)
            arms[("dense", "sparse")[i]] = stats
        rows[("facing", "reversed")[reverse]] = dict(
            exact_energy=list(map(str, means)), arms=arms
        )
    # Every row of the fixed-double exchange Laplacian has at most 6N
    # neighbours and the diagonal interaction correction is nonpositive.
    # The sharp dense reference is determined by installed-port degrees
    # and by edges joining different fair digits.
    limits = {}
    for name, assembly in (("one", digits[:1]), ("array", digits)):
        labels = encoded(assembly, False)
        n = 2 * len(assembly)
        total_degree = sum(int(car.degree[x]) for x in labels)
        cross = sum(
            a in labels and b in labels and labels[a][:2] != labels[b][:2]
            for a, b in car.seams
        )
        baseline = Q(192 * n) + Q(total_degree, 4) - Q(65 * cross, 4)
        assert (
            baseline == expected(car, labels, 0)
            and total_degree <= 12 * n
            and 2 * (cross + n) <= total_degree
        )
        dense_minimum = Q(455 * n, 4)
        cap = 198 * n
        assert (
            cap / baseline <= Q(792, 455) < Q(1139, 500) and dense_minimum <= baseline
        )
        limits[name] = dict(
            doubles=n,
            installed_degree=total_degree,
            cross_edges=cross,
            dense_energy=str(baseline),
            energy_upper=cap,
            maximum_ratio=str(cap / baseline),
        )
    result = dict(shots=SHOTS, digits=digits, cases=rows, spectral_capacity=limits)
    p = tr.HERE / "packing.json"
    if write:
        p.write_text(json.dumps(result, indent=1) + "\n")
    else:
        assert json.loads(p.read_text()) == result
    print(
        len(digits),
        "independent pairs",
        [(k, v["exact_energy"]) for k, v in rows.items()],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
