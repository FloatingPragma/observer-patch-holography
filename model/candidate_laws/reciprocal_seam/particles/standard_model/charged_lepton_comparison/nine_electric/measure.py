"""Census of sharp pure electric responses and two return channels on each nine-position tree."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp

from ..weak_reactions.packing import lowering, matching, tensor
from .circuit import (
    EXAMPLES,
    GENERATORS,
    HERE,
    WORDS,
    layout,
    native,
    predicted,
    survey,
)


def controls():
    a = matching([(0, 1), (2, 3)])
    b = {(0, 1): 1, (2, 3): -1, (0, 4): -1, (1, 4): -1, (2, 4): 1, (3, 4): 1}
    c = matching([(5, 6), (7, 8)])
    d = {(5, 6): 1, (7, 8): -1, (4, 5): -1, (4, 6): -1, (4, 7): 1, (4, 8): 1}
    vectors = [tensor(a, c), tensor(b, c), tensor(a, d)]
    out = sp.Matrix([[x.get(w, 0) for x in vectors] for w in WORDS])
    assert out.T * out == sp.diag(16, 24, 24)
    assert all(sum(abs(x) for x in row) <= 1 for row in out.tolist())
    return out


def minimality():
    # With only 24 owners the nine positions and fifteen positive cells exhaust the inventory.
    # All stem and fork relays then carry +1, and an arm has at most 15 positive cells.
    possible, checked = [], 0
    for d, ell, t in product(range(1, 8), range(1, 16), range(4)):
        size = 2 * d + ell + 4 * t
        if size > 15:
            continue
        checked += 1
        pair_sum = sum(2 * t + i for i in range(1, d + 1))
        side_sum = sum(4 * t + 2 * d + i for i in range(1, ell + 1))
        if 2 * (t + pair_sum + side_sum) == 3 * (1 + d + 5 * ell):
            possible.append([d, ell, t, size])
    assert possible == [[3, 2, 0, 8]]
    return dict(
        all_positive_arms_checked=checked, possible_d_stem_collar_inventory=possible
    )


def relative(word, layout):
    cost = 0
    for start, d, ell in zip(
        (0, 5), layout["lengths"], layout["stem_lengths"], strict=True
    ):
        lower = [int(i not in word) for i in range(start, start + 4)]
        y = sum(lower)
        full = lower[0] * lower[1] + lower[2] * lower[3]
        cost += 18 * d * full + 9 * ell * (y - 2) * (y - 3)
    return cost


def modular_rank(matrix, prime=101):
    # A second, integer elimination verifies the upper bound on nullity over the rationals.
    basis = {}
    for values in matrix.T.tolist():
        x = [int(v) for v in values]
        for i in range(len(x)):
            if x[i] == 0:
                continue
            if i not in basis:
                inv = pow(x[i], -1, prime)
                basis[i] = [(a * inv) % prime for a in x]
                break
            x = [(a - x[i] * b) % prime for a, b in zip(x, basis[i], strict=True)]
    return len(basis)


def census(costs, L, vectors, live):
    groups = defaultdict(list)
    for i, v in enumerate(costs):
        groups[v].append(i)
    sharp = {}
    for j in range(vectors.cols):
        values = {costs[i] for i, a in enumerate(vectors[:, j]) if a}
        if len(values) == 1:
            sharp[j] = values.pop()
    assert sorted(sharp) == live and len(set(sharp.values())) == len(live)
    shells = []
    for level, indices in sorted(groups.items()):
        M = L[:, indices]
        kernel = M.nullspace()
        rank = modular_rank(M)
        assert rank == len(indices) - len(kernel)
        labels = [j for j, q in sharp.items() if q == level]
        assert len(kernel) == len(labels)
        if labels:
            ray = vectors[indices, labels[0]]
            i = next(t for t, a in enumerate(ray) if a)
            assert kernel[0] * ray[i] == ray * kernel[0][i]
        shells.append(
            dict(
                squares=level,
                word_count=len(indices),
                rank_mod_101=rank,
                pure_dimension=len(kernel),
                sharp_tags=labels,
            )
        )
    return dict(sharp_squares=sharp, shells=shells)


def square_norm(x):
    return x.dot(x)


def circuit_pulse(v, table, sequence):
    for k in sequence:
        v = v[table[k], :]
    return v


def prepare(vectors, table, arm):
    # Adjacent exchanges are numbered locally 0, 1, 2, 3 on each five-position branch.
    def pulse(v, s):
        return circuit_pulse(v, table, [k + 4 * arm for k in s])

    initial = vectors[:, 0]
    launch = pulse(initial, [1, 3])
    w = (launch + pulse(launch, [0, 2])) / 2
    r = [1, 0, 2, 1, 0]
    assert pulse(launch, r + r) == pulse(launch, [0, 2])
    z = (w - pulse(w, r)) / 2
    even = (z + pulse(z, [0])) / 2
    odd = z - even
    assert odd == initial / 4 and even == vectors[:, 1 + arm] / 2
    assert [square_norm(x) / 16 for x in [w, z, even, odd]] == [
        sp.Rational(5, 8),
        sp.Rational(7, 16),
        sp.Rational(3, 8),
        sp.Rational(1, 16),
    ]
    # The idle and copied controls act on exactly the same accepted input.
    norm = square_norm(launch) * square_norm(z)
    assert launch.dot(z) ** 2 / norm == sp.Rational(7, 16)
    incoherent = (launch.dot(odd) ** 2 + launch.dot(even) ** 2) / norm
    assert incoherent == sp.Rational(37, 112)
    return launch, z


def phase_reading(launch, z, costs, steps):
    # Direct overlap of the released and reversed vectors on the 126 charged words.
    amplitude = 0j
    for v, w, e in zip(launch, z, costs, strict=True):
        angle = steps * e / 108
        amplitude += float(v * w) * complex(math.cos(angle), -math.sin(angle))
    return abs(amplitude) ** 2 / float(square_norm(launch) * square_norm(z))


def detector(d, launch, z, costs):
    c = []
    for steps in (0, 3, 6):
        t = steps / 3
        p = phase_reading(launch, z, costs, steps)
        prediction = (37 + 12 * math.cos(d * t / 2)) / 112
        assert abs(p - prediction) < 2e-14
        c.append(
            dict(
                electric_factors=steps,
                raw_probability=round(p, 12),
                normalized_return=round(p * 16 / 7, 12),
            )
        )
    return c


def trials(detectors):
    # One count per selected input. The three frequencies use the same detector and gain.
    seed, count = 2026120202, 262144
    rng = np.random.default_rng(seed)
    probabilities = {"copied": 37 / 112, "no_wait": 7 / 16}
    for d, detector in sorted(detectors.items()):
        probabilities["d" + str(d)] = detector[-1]["raw_probability"]
    radius = math.sqrt(math.log(2 * len(probabilities) / 0.01) / (2 * count))
    readings = []
    for key, p in probabilities.items():
        hits = int(rng.binomial(count, p))
        f = hits / count
        assert abs(p - f) < radius
        readings.append(dict(setting=key, predicted=round(p, 12), hits=hits))
    assert all(
        abs(x["hits"] - y["hits"]) > 2 * count * radius
        for i, x in enumerate(readings)
        for y in readings[:i]
    )
    return dict(
        seed=seed,
        attempts_per_selected_input=count,
        simultaneous_radius_99=math.ceil(radius * 10**12) / 10**12,
        readings=readings,
    )


def run(collider, archive):
    graph, rows, header = survey(collider, archive)
    L, vectors = lowering(WORDS), controls()
    assert L.shape == (84, 126)
    assert (L * vectors).is_zero_matrix and modular_rank(L) == 84
    layouts, detectors = {}, {}
    for name in EXAMPLES:
        setup = layout(graph, rows, name)
        raw = native(collider, setup)
        table = raw.pop("permutations")
        source = sp.Matrix(raw.pop("source_times_four"))
        assert source == vectors[:, 0] or source == -vectors[:, 0]
        raw["launch_sign"] = 1 if source == vectors[:, 0] else -1
        raw["permutation_sha256"] = sha256(
            json.dumps(table, separators=(",", ":")).encode()
        ).hexdigest()
        offsets, costs = predicted(setup)
        assert costs == raw["squares"]
        assert [c - min(costs) for c in costs] == [relative(w, setup) for w in WORDS]
        spectrum = census(costs, L, vectors, [0, 1, 2])
        x, y, z = (spectrum["sharp_squares"][i] for i in range(3))
        d, e = setup["lengths"]
        assert (y - x, z - x) == (18 * d, 18 * e)
        spectrum["charged_lines"] = [str(F(i, 36)) for i in (x, y, z)]
        spectrum["fraction"] = str(F(y - x, z - x))
        tests = []
        for arm, length in enumerate((d, e)):
            launch, mixture = prepare(vectors, table, arm)
            response = detector(length, launch, mixture, costs)
            tests.append(response)
            if length in detectors:
                assert response == detectors[length]
            detectors[length] = response
        out = dict(
            layout=setup,
            tree_offsets_and_distal=offsets,
            collider=raw,
            spectrum=spectrum,
            left_then_right=tests,
        )
        if name == "central":
            moved, prices = predicted(setup, alternative=True)
            assert prices == raw["changed_reference_squares"]
            out["control"] = dict(
                tree_offsets_and_distal=moved, spectrum=census(prices, L, vectors, [0])
            )
        layouts[name] = out
    a, b = layouts["central"], layouts["held"]
    assert a["layout"]["sites"] == b["layout"]["sites"]
    assert a["layout"]["births"] == b["layout"]["births"]
    assert [
        x - y
        for x, y in zip(a["collider"]["squares"], b["collider"]["squares"], strict=True)
    ] == [12] * 126
    return dict(
        **header,
        minimality=minimality(),
        generators=GENERATORS,
        upper_words=["".join(map(str, w)) for w in WORDS],
        signed_tag_numerators=[list(map(int, row)) for row in vectors.tolist()],
        squared_norms=[16, 24, 24],
        weak_rank=84,
        layouts=layouts,
        return_detector=trials(detectors),
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = json.dumps(run(args.collider, args.archive), indent=2) + "\n"
    if args.verify:
        assert output == (HERE / "readings.json").read_text()
        print(
            "Verified all four electric apertures and the 126-word reference control."
        )
    else:
        print(output, end="")
