"""How many additive readings do the raw filter counts require?

Inputs are the two sets of signed counts, the contact order and the
transfer columns of the frozen forecasts. The dimension check uses no
angular codebook, spatial coordinates, supplied alignment or held controls.
The separate range comparison gives each filter equal Euclidean weight.
"""

import json
from fractions import Fraction as Q
from math import exp
from pathlib import Path

from .registration import digest

BASE = Path(__file__).resolve().parent
GROUPS = {"H": ("BDHI", "HPI"), "K": ("ACEFG", "GJK")}
PIVOTS = ("DG", "GH", "GI")
N = 2**22
SCALE = 100000
EPS = Q(1, 200)  # unhalved signed means
TRANSFER = Q(1605, 10**6)  # two site estimates and forecast rounding
FLOOR = Q(1, 20)


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def signed(reports):
    table = {}
    for edge, counts in reports.items():
        assert len(counts) == 12
        assert all(min(r) >= 0 and sum(r) == N for r in counts)
        vector = [plus - minus for plus, minus, _ in counts]
        table[edge] = vector
        table[edge[::-1]] = [-x for x in vector]
    assert len(table) == 2 * len(reports)
    return table


def margins(rows):
    """Integer leading minors of 400 M M^T - D^2 I. M/D is the reading."""
    den = 2 * N * SCALE
    g = [
        [
            FLOOR.denominator**2 * dot(u, v) - int(i == j) * den**2
            for j, v in enumerate(rows)
        ]
        for i, u in enumerate(rows)
    ]
    (a, b, c), (_, d, e), (_, _, f) = g
    return [a, a * d - b**2, a * d * f + 2 * b * c * e - a * e**2 - d * c**2 - f * b**2]


def lower(filters, layers, currents):
    """Use every active contact in the three layers, including BC on six."""
    offset, rows, total, active = 0, [], Q(0), []
    for t in range(6):
        edges = layers[t % len(layers)]
        js = currents[offset : offset + len(edges)]
        offset += len(edges)
        if t < 3:
            continue
        row = [
            sum(j * filters[edge][k] for edge, j in zip(edges, js, strict=True))
            for k in range(12)
        ]
        rows.append(row)
        active.append(dict(zip(edges, js, strict=True)))
        # Each true unhalved contrast lies in [-1,1]. Bound all twelve
        # entries simultaneously, then sum squared Frobenius errors.
        size = len(edges) * TRANSFER + EPS * Q(sum(map(abs, js)), SCALE)
        total += 3 * size**2
    minors = margins(rows)
    assert min(minors) > 0 and total < Q(1, 100) ** 2
    return {
        "currents_times_100000": active,
        "principal_minors": minors,
        "squared_error_bound": str(total),
    }


def upper(basis, banks):
    """Find one common rank-three fit and require the cycle to close."""
    anchors = [basis[k] for k in PIVOTS]
    axes, worst = {}, 0
    for bank in banks:
        for edge, series in bank.items():
            matches = []
            for i, ref in enumerate(anchors, 1):
                for sign in (-1, 1):
                    distance = max(
                        abs(x - sign * y) for x, y in zip(series, ref, strict=True)
                    )
                    if distance * EPS.denominator <= N:
                        matches.append((sign * i, distance))
            assert len(matches) == 1
            axis, err = matches[0]
            assert axes.setdefault(edge, axis) == axis
            worst = max(worst, err)
    assert len(axes) == 24 and all(axes[e[::-1]] == -v for e, v in axes.items())
    cycle = [axes[edge] for edge in ("GH", "HJ", "JP", "PK", "KI", "IG")]
    assert all(cycle.count(i) == cycle.count(-i) for i in (1, 2, 3))
    return {
        "steps": {e: a for e, a in sorted(axes.items()) if e[0] < e[1]},
        "circuit": cycle,
        "largest_signed_difference_times_trials": worst,
    }


def correspondence(first, second):
    """A common exact mean must fit both intervals, even on just these edges."""
    mapping = []
    for i in range(12):
        options = [
            j
            for j in range(12)
            if all(abs(first[e][i] - second[e][j]) * 100 <= N for e in PIVOTS)
        ]
        assert len(options) == 1
        mapping.extend(options)
    assert sorted(mapping) == list(range(12))
    return mapping


def reorder(bank, mapping):
    return {e: [row[j] for j in mapping] for e, row in bank.items()}


def crossed(bank):
    """Use fresh circuit counts in each group's own filter order."""
    paths = ("GH", "IK", "GIK", "IGH")
    squared = {}
    for path in paths:
        edges = [path[j : j + 2] for j in range(len(path) - 1)]
        x = [sum(bank[e][k] for e in edges) for k in range(12)]
        squared[path] = dot(x, x)
    den = (2 * N) ** 2
    assert max(squared["GH"], squared["IK"]) < den
    assert min(squared["GIK"], squared["IGH"]) > den * Q(17008, 10000) ** 2
    error = Q(87, 10000)
    assert 3 * EPS**2 < error**2
    assert 3 * (Q(17008, 10000) - 2 * error) > 5 * (1 + error)
    return squared


def run():
    names = ["loop_forecast", "split_ports", "loop_pulses", "end_map"]
    files = {k: BASE / (k + ".json") for k in names}
    plan, angles, pulses, order = (json.loads(f.read_bytes()) for f in files.values())
    assert plan["pulse_sha256"] == digest(files["loop_pulses"])
    assert plan["angles_sha256"] == digest(files["split_ports"])
    assert len({d["manifest_sha256"] for d in [plan, pulses, angles, order]}) == 1
    assert angles["attempts_per_filter"] == pulses["angle_trials"] == N
    assert plan["scale"] == SCALE and plan["stops"] == list(range(31))
    layers = order["layers"]
    assert layers[3:] + layers[:1] == [["DG"], ["GH"], ["BC", "GI"]]
    trees = {k: signed(angles["reports"][a]) for k, (a, _) in GROUPS.items()}
    circuits = {k: signed(pulses["signed_filters"][b]) for k, (_, b) in GROUPS.items()}
    match = correspondence(trees["H"], trees["K"])
    same_index = max(
        abs(trees["H"][e][j] - trees["K"][e][j]) for e in PIVOTS for j in range(12)
    )
    assert same_index * 100 > N
    banks = [
        trees["H"],
        reorder(trees["K"], match),
        circuits["H"],
        reorder(circuits["K"], match),
    ]
    assert sum(map(len, banks)) == 2 * 28
    fits = {k: upper(table, banks) for k, table in zip(GROUPS, banks[:2], strict=True)}
    assert fits["H"]["steps"] == fits["K"]["steps"]
    return {
        "manifest_sha256": plan["manifest_sha256"],
        "inputs": {k: digest(f) for k, f in files.items()},
        "K_filters_in_H_order": match,
        "same_index_error_times_trials": same_index,
        "signed_mean_sampling_bound": 2 * 336 * exp(-N * (float(EPS) - 1e-10) ** 2 / 2),
        "active": {
            k: lower(table, layers, plan["predictions"][k]["net_current"][0])
            for k, table in trees.items()
        },
        "squared_lengths_times_denominator": {
            k: crossed(b) for k, b in circuits.items()
        },
        "common_fits": fits,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
