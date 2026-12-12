"""Resolve the c5 energy spectrum on the selected positive split."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial, isqrt
from pathlib import Path

import numpy as np

from ...coherent_exit.overlap import pairs
from ...coherent_exit.overlap.common.attainable.score import LOOPS
from ..check import (
    DETECTOR,
    DETECTOR_HASH,
    MANIFEST,
    Meter,
    S,
    adjacency,
    arms,
    kernel,
    norm6,
    require,
    sharp_words,
    source,
)

OUTPUT = Path(__file__).with_name("receipt.json")
UNIT = 10**8
TOP = F(5076, 1000)
BOTTOM = F(21472, 10000)


def energy_lines(g, m):
    # Rank, residual and spectral isolation checks on all 26 proposed lines.
    cal = pairs.Calendar(g, m)
    raw = (pairs.HERE / "lines.json").read_bytes()
    lines = json.loads(raw)
    a, b = F(lines[0][0], S) - F(1, 10**8), F(lines[-1][0], S) - F(1, 10**8)
    require(1 < a < b and F(lines[-1][0], S) + F(1, 10**8) < 9, "line range")
    for root, gap in [(a, BOTTOM), (b, TOP)]:
        require(gap**2 < 4 * root * (1 - root / 36), "quantum lower bound")
    return cal, sha256(raw).hexdigest()


def floor(m, sites, q):
    return m.work(
        tuple([a for a, x in zip(sites, q, strict=True) if x == y] for y in [1, -3])
    )


def anatomy(g, m, data, record):
    r = json.loads(arms.SRC.read_bytes())["positive"]
    (_, _, C, k), (_, _, edges, end, holders, _, _, T) = arms.controls()
    ids = list(holders)
    words = list(sharp_words(1))
    graph = adjacency(words)
    require(end == record["occupied"] and len(ids) == 63, "detector support")
    start = data["positive"]["sites"]
    initial = [floor(m, start, q) for q in words]
    final = [floor(m, end, q) for q in words]
    require(BOTTOM + min(final) - max(initial) > F(1762, 1000), "nominal range")
    gap = F(436, 1000)
    keep = [
        i for i, v in enumerate(final) if any(u - v in (0, gap, -gap) for u in initial)
    ]
    degree = max(len(set(graph[i]) & set(keep)) for i in keep)
    require(len(keep) == 18 and degree == 5, "resonant assignments")

    # Start the calibrated detector from each output vacuum. T is the tree
    # with the required divergence. Subtract the word's closing sequence.
    E = -T * S
    for index, i in enumerate(ids):
        potential = m.exact[:, end] @ np.array(words[i], dtype=object)
        E[index] += np.array(
            [(potential[a] - potential[b]) * S // m.den for a, b in edges]
        )
    B = np.zeros((len(ids), len(k)), dtype=np.int64)
    raw = LOOPS.read_bytes()
    require(sha256(raw).hexdigest() == record["loops_sha256"], "loop programme")
    kicks = np.array(json.loads(raw)) @ C[:, :26].T
    for step in range(11):
        E -= kicks[:, step] * S
        if step < 10:
            E, B = arms.advance(E, B, C, k)
    A = np.zeros((len(ids), len(ids)), dtype=object)
    for x, i in enumerate(ids):
        for h in graph[i]:
            if h not in holders:
                continue
            y = ids.index(h)
            q = norm6(E[x] - E[y], B[x] - B[y], C, k)
            d = max(0, isqrt(q // 6) - 2 * (11 + 10 * 30))
            A[x, y] = -((-UNIT * 216 * S * S) // (216 * S * S + d * d))
    require(np.array_equal(A, A.T) and np.count_nonzero(A) == 432, "exchange pairs")
    v = np.ones(len(A), dtype=object)
    for _ in range(16):
        v += A @ v // UNIT
    require(
        min(v) > 0 and np.all(1000 * (A @ v) <= 6954 * UNIT * v), "positive certificate"
    )
    vacuum = dict(
        maximum_launch_gradient=str(max(initial)),
        minimum_output_gradient=str(min(final)),
        exact_ladder_resonant=keep,
        ladder_vacuum_ceiling=degree,
        output_assignments=ids,
        upper_matrix_scale=UNIT,
        upper_matrix_sha256=sha256(json.dumps(A.tolist()).encode()).hexdigest(),
        positive_vector=v.tolist(),
        vacuum_ceiling_thousandths=6954,
    )
    return vacuum, r, initial, final, graph


def with_tail(probability, mu):
    # sqrt is rounded up before charging both cross terms.
    r = mu / probability
    root = F(1 + isqrt((r * S * S) // 1), S)
    error = 16 * root + 8 * r
    return dict(
        split_probability=str(probability),
        excited_probability_upper=str(r),
        small_supply_upper_millionths=-((-(F(6954, 1000) + error) * 10**6) // 1),
        ladder_upper_millionths=-((-(5 + error) * 10**6) // 1),
    )


def fastest(cal, data, record, trial, initial, final, radius, mu):
    idx, j, first, last = next(r for r in trial["assignments"] if r[0] == 67)
    require(j == 10 and not first, "empty first turn")
    q = dict(zip(data["positive"]["sites"], list(sharp_words(1))[j], strict=True))
    x = np.zeros(len(cal.edges), dtype=object)
    for a, b in last:
        x[cal.edges.index((a, b))] = q.get(b, 0) - q.get(a, 0)
    hint = cal.V[-1]
    # The projected norm error is at most 2.6e-7 times the pulse norm.
    require((hint @ x) ** 2 * 10**8 > 5299**2 * (hint @ hint), "top-line projection")
    require(
        x @ x == 3 and F(5299, 10000) - F(1, 10**6) - radius > F(528, 1000), "pulse"
    )
    require(F(528, 1000) ** 2 / 108 > F(1, 400), "mean quanta")
    prob = F(dict(record["weights"])[idx] ** 2, 81 * record["controller_M"])
    require(prob > F(9, 10000), "retained launch mass")
    offset = final[idx] - max(initial)
    comparisons = []
    for n, k in [(1, 1), (3, 2), (5, 3), (7, 4)]:
        # Supply strictly below k largest quanta plus the gradient offset.
        out = prob * F(399, 400) / (400**n * factorial(n))
        upper = mu ** (n - k + 1) / factorial(n - k + 1)
        require(out > upper, "tail test")
        comparisons.append(
            dict(
                output_count=n,
                input_minimum=n - k + 1,
                supply_floor_thousandths=(k * TOP + offset) * 1000 // 1,
                target_probability_lower=str(out),
                available_probability_upper=str(upper),
            )
        )
    return dict(
        output=idx,
        launch=j,
        current=last,
        weight=str(prob),
        gradient_offset=str(offset),
        tail_witnesses=comparisons,
    )


def run(archive=False):
    data, g = source(archive)
    require(kernel() == 36 and data["level1_manifest_sha256"] == MANIFEST, "release")
    m = Meter(g)
    raw = DETECTOR.read_bytes()
    record = json.loads(raw)
    require(
        sha256(raw).hexdigest() == DETECTOR_HASH
        and arms.steps() == record["sharp_sha256"],
        "selected split",
    )
    cal, lines = energy_lines(g, m)
    vacuum, r, initial, final, _ = anatomy(g, m, data, record)
    radius = F(data["positive"]["residual_radius"])
    mu = radius**2 / 36
    prob = F(record["given_herald"])
    bounds = [with_tail(p, mu) for p in [prob, F(1, 100)]]
    require(
        bounds[0]["small_supply_upper_millionths"] < 6976000
        and bounds[0]["ladder_upper_millionths"] < 5022000
        and bounds[1]["small_supply_upper_millionths"] < 7000000,
        "movement ceiling",
    )
    return dict(
        release=data["release"],
        manifest=MANIFEST,
        detector_sha256=DETECTOR_HASH,
        lines_sha256=lines,
        quantum_lower=str(BOTTOM),
        top_quantum_lower=str(TOP),
        launch_mean_quanta_upper=str(mu),
        vacuum=vacuum,
        bounds=bounds,
        tail=fastest(cal, data, record, r, initial, final, radius, mu),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", action="store_true")
    p.add_argument("--create", action="store_true")
    args = p.parse_args()
    result = run(args.archive)
    output = json.dumps(result, indent=2) + "\n"
    if args.create:
        with OUTPUT.open("x") as f:
            f.write(output)
    else:
        require(output == OUTPUT.read_text(), "receipt")
    print(result["bounds"], result["tail"]["tail_witnesses"])
