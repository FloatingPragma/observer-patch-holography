"""Reconstruct three groups from returned exchanges, then cost all their cuts."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

import networkx as nx
import numpy as np

from ...row_13.weak_partner_binding.measure import (
    HOST,
    MANIFESTS,
    Calendar,
    Direct,
    Meter,
    Q,
    enrollment,
    rates,
    record,
    require,
    twin,
)
from ..production_current.measure import OLD, PROBE, SOURCE, colour_arms

HERE = Path(__file__).resolve().parent
MARKED = (*OLD, PROBE)
PAIRS = list(combinations(MARKED, 2))


def prepare(s):
    # Verify all four collar blocks before using a representative one.
    s.tree.add_edges_from((c, v) for c, a, b in SOURCE for v in (a, b))
    require(nx.is_tree(s.tree) and set(s.tree) == set(MARKED), "Exchange tree")
    blocks = defaultdict(Counter)
    for word, sign in colour_arms()[0].items():
        even, odd = s.filters(s.direct(word))
        require(twin.norm(even) == 3 * twin.norm(odd), "BC acceptance")
        for (x, d, t), k in even.items():
            require(k == -sign * (2, -1, -1)[record(s.sites, x)[1]], "Minority sign")
            blocks[t][x, d, ()] = k
    first = next(iter(blocks.values()))
    require(
        len(blocks) == 4 and all(v == first for v in blocks.values()),
        "Same collar response",
    )
    source = first
    for c, a, b in SOURCE:
        new = Counter()
        for obs, k in source.items():
            require(source.get(s.swap(obs, s.path(a, b))) == -k, "Input pair parity")
            twin.add(new, obs, k)
            for u in (a, b):
                twin.add(new, s.swap(obs, s.path(c, u)), -k)
        require(twin.norm(new) == 3 * twin.norm(source), "Local projector rate")
        source = new
    require(len(source) == 7776, "Three full antisymmetric groups")
    return source


def separate_positions(s, source):
    blocks = defaultdict(Counter)
    labels = Counter()
    fields = {}
    for obs, k in source.items():
        x, d, _ = obs
        pos = tuple(next(v for v in g if x[v] in (4, 5)) for g in SOURCE)
        sector, i = record((*pos, PROBE), x)
        require(
            all(sum(x[v] in (1, 2, 3) for v in g) == 2 for g in SOURCE), "Occupancy"
        )
        blocks[pos][obs] = k
        labels[pos, sector, i] += k * k
        require(fields.setdefault((pos, sector, i), d) == d, "No colour copy in links")
    require(set(blocks) == set(product(*SOURCE)), "All 27 placements")
    check = Counter()
    for pos, block in blocks.items():
        require(twin.norm(block) * 27 == twin.norm(source), "Uniform placement")
        history = defaultdict(list)
        for obs, k in block.items():
            sector, i = record((*pos, PROBE), obs[0])
            require(
                labels[pos, sector, i] * 12 == (4, 1, 1)[i] * twin.norm(block),
                "Sector weights",
            )
            for u in pos:
                y = s.swap(obs, s.path(u, PROBE))
                history[y].append((sector, i, u, k))
        require(
            rates(history) == [0, F(2, 9), F(1, 3), F(1, 3)],
            "Unread weak test and copies",
        )
        require(
            all(
                sorted(abs(v[-1]) for v in row) == [1, 1, 2] for row in history.values()
            ),
            "Saturation",
        )
        check[len(history)] += 1
    return labels, fields, check


def pair_reader(s, calendar, source):
    odds = {}
    dephased = {}
    stepped = {}
    n = twin.norm(source)
    for a, b in PAIRS:
        path = s.path(a, b)
        # A nonzero curl of the initial field difference leaves a magnetic copy.
        has_curl = np.any(s.current(path) @ calendar.C)
        overlap = diag = after = 0
        for obs, k in source.items():
            y = s.swap(obs, path)
            k2 = source.get(y, 0)
            overlap += k * k2
            if y == obs:
                diag += k * k
            if not has_curl or Q[obs[0][a]] == Q[obs[0][b]]:
                after += k * k2
        odds[a, b] = F(n - overlap, 2 * n)
        dephased[a, b] = F(n - diag, 2 * n)
        stepped[a, b] = F(n - after, 2 * n)

    def recover(scores):
        groups = nx.Graph()
        groups.add_nodes_from(MARKED)
        groups.add_edges_from(p for p, q in scores.items() if q == 1)
        return sorted(sorted(r) for r in nx.connected_components(groups))

    groups = recover(odds)
    require(
        groups == sorted([sorted(g) for g in SOURCE] + [[PROBE]])
        and sum(p == 1 for p in odds.values()) == 9,
        "Identify three distinct triples",
    )
    require(max(dephased.values()) <= F(1, 2), "Diagonal comparison")
    return {
        "groups": groups,
        "dephased_groups": recover(dephased),
        "one_free_step_groups": recover(stepped),
        "columns": ["a", "b", "initial_odd", "dephased_odd", "one_free_step_sharp_odd"],
        "pairs": [
            [a, b, str(odds[a, b]), str(dephased[a, b]), str(stepped[a, b])]
            for a, b in PAIRS
        ],
    }


def work(s, calendar, weights, fields):
    # Integer moments on native field changes. Test the absolute reference separately.
    n = sum(weights.values())
    first, second = (np.zeros(len(s.edges), dtype=int) for _ in range(2))
    cuts = Counter()
    digest = sha256()
    for key, d in sorted(fields.items()):
        pos, sector, i = key
        w = weights[key]
        v = np.array(d)
        first += v * w
        second += v * v * w
        boundary = calendar.D @ (s.base + v)
        readings = tuple(sum(boundary[j] for j in g) for g in SOURCE)
        require(
            set(readings) == {-1, 2}
            and readings[i] == (2 if sector == 0 else -1)
            and sum(readings) == -boundary[PROBE] == 3 * sector,
            "Region and external comparison",
        )
        require(
            all(z == 0 for j, z in enumerate(boundary) if j not in MARKED),
            "Entire outside",
        )
        cuts[tuple(int(z) for z in readings)] += w
        digest.update(bytes([*pos, sector, i, *(x + 128 for x in d)]))
    var = [
        F(int(n * y - x * x), 18 * n * n) for x, y in zip(first, second, strict=True)
    ]
    mean = s.base + np.array([F(int(x), n) for x in first], dtype=object)
    flat = mean @ mean / 18
    total = flat + sum(var)
    direct = sum(
        weights[k] * ((s.base + d) @ (s.base + d)) for k, d in fields.items()
    ) / (18 * n)
    require(total == direct, "Exact work split")
    by_edge = {e: t for e, t in zip(s.edges, var, strict=True) if t}
    require(all(s.tree.has_edge(*e) for e in by_edge), "Variance outside the tree")
    # For any ambient cut the tree edges crossing it are fixed by its ten bits.
    minima = {}
    count = Counter()
    for mask in range(1, 2 ** len(MARKED) - 1):
        inside = {a for i, a in enumerate(MARKED) if mask >> i & 1}
        split = any(0 < len(inside.intersection(g)) < 3 for g in SOURCE)
        if split:
            case = "split"
            floor = F(17, 162)
        else:
            qcount = Counter()
            for q, w in cuts.items():
                qin = sum(x for x, g in zip(q, SOURCE, strict=True) if g[0] in inside)
                if PROBE in inside:
                    qin -= sum(q)
                qcount[qin] += w
            require(
                all((i - j) % 3 == 0 for i, j in product(qcount, repeat=2)),
                "Whole transfers",
            )
            floor = F(
                sum(
                    abs(i - j) * w * v
                    for i, w in qcount.items()
                    for j, v in qcount.items()
                ),
                12 * n * n,
            )
            require(floor >= F(11, 144), "Weak floor")
            case = "whole_" + str(floor)
        actual = sum(
            z for (a, b), z in by_edge.items() if (a in inside) != (b in inside)
        )
        require(actual >= floor, "Cut witness")
        count[case] += 1
        minima[case] = min(actual, minima.get(case, actual))
    diam = max(nx.shortest_path_length(s.graph, a, b) for a, b in PAIRS)
    require(F(11, 144) * diam <= sum(var), "Layer bound")
    return {
        "mean_field_work": str(flat),
        "variance_work": str(sum(var)),
        "total": str(total),
        "decimal": round(float(total), 12),
        "diameter": diam,
        "hop_ceiling_from_variance": int(sum(var) * 144 // 11),
        "nonzero_variance_work": [[*e, str(t)] for e, t in by_edge.items()],
        "nontrivial_cuts": dict(count),
        "least_boundary_work": {k: str(v) for k, v in minima.items()},
        "field_classes": len(fields),
        "field_sha256": digest.hexdigest(),
        "joint_thirds": [[*r, str(F(w, n))] for r, w in sorted(cuts.items())],
    }


def run(archive, ldc):
    graph = enrollment(archive)
    calendar = Calendar(graph, archive)
    meter = Meter(graph)
    native = twin.columns(ldc)
    s = Direct(graph, meter, native, HOST, (0, 9))
    source = prepare(s)
    weights, fields, check = separate_positions(s, source)
    reader = pair_reader(s, calendar, source)
    return {
        "level1_manifest_sha256": MANIFESTS["level1"],
        "sphere_sha256": calendar.digest,
        "wasm_sha256": native["wasm_sha256"],
        "reader_sha256": native["reader_sha256"],
        "host": HOST,
        "tree": sorted(tuple(sorted(e)) for e in s.tree.edges),
        "herald_given_prepared_tips": "1/36",
        "words_per_collar": len(source),
        "collars": 4,
        "weak_outputs_per_placement": dict(check),
        "weak_common": "0",
        "probe_copy": "2/9",
        "route_copy": "1/3",
        "reader": reader,
        "work": work(s, calendar, weights, fields),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    obj = json.loads(json.dumps(run(args.archive, args.ldc)))
    path = HERE / "readings.json"
    if args.write:
        path.write_text(json.dumps(obj, indent=2) + "\n")
    else:
        require(obj == json.loads(path.read_text()), "Changed readings")
    print(obj["reader"]["groups"], obj["reader"]["one_free_step_groups"], obj["work"])
