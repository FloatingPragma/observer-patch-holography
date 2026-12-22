"""Reduce only the public tag comparisons, raw gateway signs and blinded trial histograms."""

from collections import Counter, deque
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import random
import struct

HERE = Path(__file__).resolve().parent
LOG2 = math.log(2)


def information(left, right):
    """Mutual information in nats for an equally likely pair of input labels."""
    p = [v / sum(left) for v in left]
    q = [v / sum(right) for v in right]
    return sum(
        x * math.log(2 * x / (a + b)) / 2 for a, b in zip(p, q) for x in (a, b) if x
    )


def binomial(k, p):
    return [math.comb(k, j) * p**j * (1 - p) ** (k - j) for j in range(k + 1)]


def parity(h):
    return (h & 1) ^ (h >> 1)


def cycles(n, edges):
    # A potential at a vertex is its binary difference from its tree root.
    parents = list(range(n))
    sizes = [1] * n
    values = [0] * n
    tree = [[] for _ in range(n)]

    def find(x):
        if parents[x] != x:
            root, value = find(parents[x])
            values[x] ^= value
            parents[x] = root
        return parents[x], values[x]

    odd = remaining = selected = 0
    first = None
    for a, b, bit in sorted((min(a, b), max(a, b), v) for a, b, v in edges):
        x, p = find(a)
        y, q = find(b)
        if x == y:
            remaining += 1
            if p ^ q != bit:
                odd += 1
                if first is None:
                    first = (a, b, bit)
        else:
            if sizes[x] < sizes[y]:
                x, y = y, x
            parents[y] = x
            sizes[x] += sizes[y]
            values[y] = p ^ q ^ bit
            selected += 1
            tree[a].append((b, bit))
            tree[b].append((a, bit))
    if selected != n - 1 or remaining != len(edges) - n + 1:
        raise ValueError("The test requires a connected reciprocal graph")
    witness = None
    if first is not None:
        a, b, last = first
        todo = deque([a])
        prev = {a: None}
        while b not in prev:
            u = todo.popleft()
            for v, value in tree[u]:
                if v not in prev:
                    prev[v] = (u, value)
                    todo.append(v)
        nodes = [b]
        bits = [last]
        while nodes[-1] != a:
            u, v = prev[nodes[-1]]
            nodes.append(u)
            bits.append(v)
        if sum(bits) % 2 != 1:
            raise ValueError("Witness does not have odd parity")
        witness = {
            "cells": list(reversed(nodes)),
            "edge_parities": list(reversed(bits)),
        }
    return {
        "cells": n,
        "edges": len(edges),
        "independent_cycles": remaining,
        "odd": odd,
        "cycle_witness": witness,
    }


def check_small():
    graph = list(itertools.combinations(range(4), 2))
    vals = Counter(
        cycles(4, [(a, b, v) for (a, b), v in zip(graph, bits)])["odd"]
        for bits in itertools.product(range(2), repeat=6)
    )
    assert vals == {0: 8, 1: 24, 2: 24, 3: 8}
    return dict(sorted(vals.items()))


def training_reader(records):
    counts = [[0] * 9 for _ in range(2)]
    for a, b, h, w in records:
        counts[parity(h)][w.bit_count()] += 1
    return [
        int(
            (counts[1][j] + 0.5) / (sum(counts[1]) + 4.5)
            > (counts[0][j] + 0.5) / (sum(counts[0]) + 4.5)
        )
        for j in range(9)
    ]


def decode(records, rule, control):
    labels = [parity(h) for _, _, h, _ in records]
    if control == "permuted_truth":
        labels = labels[1:] + labels[:1]
    counts = [[0, 0], [0, 0]]
    bins = [[0] * 9 for _ in range(2)]
    for truth, (_, _, h, w) in zip(labels, records):
        k = 8 * (w & 1) if control == "copied_first" else w.bit_count()
        counts[truth][rule[k]] += 1
        bins[truth][k] += 1
    balanced = (counts[0][0] / sum(counts[0]) + counts[1][1] / sum(counts[1])) / 2
    return {
        "truth_by_call_equal_then_unlike": counts,
        "error_by_truth": [
            counts[0][1] / sum(counts[0]),
            counts[1][0] / sum(counts[1]),
        ],
        "held_balanced_accuracy": balanced,
        "balanced_information_of_call_nats": information(*counts),
        "balanced_information_of_count_nats": information(*bins),
    }


def survey(raw):
    cursor = 0
    reports, learn = [], []
    for level in (0, 1, 2, 6):
        n, m = struct.unpack_from("<II", raw, cursor)
        cursor += 8
        if n != 20 * 4**level or 2 * m != 3 * n:
            raise ValueError("Wrong formation size")
        rows = list(struct.iter_unpack("<IIBB", raw[cursor : cursor + 10 * m]))
        cursor += 10 * m
        if len({(min(a, b), max(a, b)) for a, b, h, w in rows}) != m:
            raise ValueError("Repeated interface")
        edges = [(a, b, parity(h)) for a, b, h, w in rows]
        result = cycles(n, edges)
        generator = random.Random(219881)
        local = [generator.randrange(2) for _ in range(n)]
        control = cycles(n, [(a, b, local[a] ^ local[b]) for a, b, h, w in rows])
        if control["odd"]:
            raise ValueError("Single-tag control violates its own cycle law")
        result["one_cell_tag_control_odd"] = control["odd"]
        result["level"] = level
        # Fix the classifier on small boards, before handling the held board.
        if level < 6:
            learn.extend(rows)
            if level == 2:
                rule = training_reader(learn)
        else:
            score = {
                test: decode(rows, rule, test)
                for test in ("recorded", "permuted_truth", "copied_first")
            }
        reports.append(result)
    if cursor != len(raw):
        raise ValueError("Unexpected trailing bytes")
    return {
        "boards": reports,
        "calibration_gates": len(learn),
        "learned_calls": rule,
        "held": score,
        "tetrahedron_odd_cycle_distribution": check_small(),
    }


def laboratories(measurements):
    data = measurements["laboratories"]
    n = data["trials_per_conditional_arm"]
    if (
        n != 32768
        or data["native_negative_probabilities"] != [round(1 / 3, 14), 0.5]
        or data["largest_isotropic_stock_change"] > 1e-12
    ):
        raise ValueError("Local quantum calibration or enrollment failed")
    lengths = (1, 4, 8, 16, 32, 64)
    bound = math.sqrt(math.log(2 * 48 / 0.01) / (2 * n))
    logs = {}
    for seed, bank in data["comparisons"].items():
        held = {}
        for k in lengths:
            methods = bank[str(k)]
            out = {}
            for method, hists in methods.items():
                maximum = 0
                for observed, p in zip(hists, (1 / 3, 1 / 2)):
                    target = (
                        binomial(k, p)
                        if method == "fresh"
                        else [1 - p] + [0] * (k - 1) + [p]
                    )
                    cumul = pred = 0
                    if sum(observed) != n or len(observed) != k + 1:
                        raise ValueError("Trial disappeared")
                    for count, prob in zip(observed, target):
                        cumul += count / n
                        pred += prob
                        maximum = max(maximum, abs(cumul - pred))
                if maximum > bound:
                    raise ValueError("Registered cumulative distribution rejected")
                out[method] = {
                    "information_nats": information(*hists),
                    "maximum_cdf_error": maximum,
                }
            held[str(k)] = out
        logs[seed] = held
    return {"simultaneous_99_percent_dkw_bound": bound, "per_laboratory": logs}


def run():
    receipt = json.loads((HERE / "measurements.json").read_bytes())
    raw = gzip.decompress((HERE / "gate-records.bin.gz").read_bytes())
    if hashlib.sha256(raw).hexdigest() != receipt["uncompressed_gate_sha256"]:
        raise ValueError("Unrecognized formation input")
    amounts = {
        str(k): 1.5 * information(binomial(k, 1 / 3), binomial(k, 1 / 2))
        for k in range(1, 129)
    }
    if not all(
        a < b for a, b in zip(list(amounts.values()), list(amounts.values())[1:])
    ):
        raise ValueError(
            "A fresh informative comparison failed to improve the posterior"
        )
    return {
        "formation": survey(raw),
        "isotropic_trials": laboratories(receipt),
        "nats_per_triangle": amounts,
        "noiseless_all_interfaces_nats_per_triangle": 1.5 * LOG2,
        "unchanged_repeat_nats_per_triangle": amounts["1"],
    }
