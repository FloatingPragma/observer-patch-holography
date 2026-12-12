"""Equal minority amplitudes, ten delivered sites and a fixed detector after release."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

import networkx as nx
import numpy as np

from ...row_12.three_regions.measure import MARKED, SOURCE, colour_arms
from ..persistent_comparison.measure import Modes, micro
from ..weak_partner_binding.measure import (
    HOST,
    MANIFESTS,
    Calendar,
    Direct,
    Meter,
    Q,
    enrollment,
    record,
    require,
    twin,
)

HERE = Path(__file__).resolve().parent
CHARGED = (6, 20, 7, 10, 11, 36, 37, 39, 78, 9)
NEUTRAL = (6, 20, 9, 10, 11, 36, 37, 39, 78, 7)


def rotate(v, j=1):
    a, b = v
    for _ in range(j % 3):
        a, b = -b, a - b
    return a, b


def norm(v):
    a, b = v
    return a * a - a * b + b * b


def add(box, obs, v):
    a, b = box.get(obs, (0, 0))
    x, y = v
    value = a + x, b + y
    if value == (0, 0):
        box.pop(obs, None)
    else:
        box[obs] = value


def minus(v):
    return -v[0], -v[1]


def cycle(s, obs):
    a, b, c = s.centres
    return s.swap(s.swap(obs, s.path(b, c)), s.path(a, b))


def fourier(s, initial):
    ports = [{} for _ in range(3)]
    for obs, v in initial.items():
        new = obs
        for j in range(3):
            for n, box in enumerate(ports):
                add(box, new, rotate(v, n * j))
            new = cycle(s, new)
        require(new == obs, "Third turn of stocks, links and collar")
    return ports


def build(s):
    """All assignments in one collar block. Values are a + b z, z³=1, z≠1."""
    s.tree.add_edges_from((c, v) for c, a, b in SOURCE for v in (a, b))
    require(nx.is_tree(s.tree) and set(s.tree) == set(MARKED), "Original tree")
    blocks = defaultdict(dict)
    for word, sign in colour_arms()[0].items():
        for (x, d, t), k in s.direct(word).items():
            require(k == -sign * (1, -1, 0)[record(s.sites, x)[1]], "Native signs")
            blocks[t][x, d, ()] = k, 0
    initial = next(iter(blocks.values()))
    require(
        len(blocks) == 4 and all(src == initial for src in blocks.values()),
        "Same signed columns in each collar",
    )
    zero, src, rev = fourier(s, initial)
    require(not zero and set(src) == set(rev) and len(src) == 288, "Cyclic herald")
    for obs, w in src.items():
        require(
            norm(w) == norm(rev[obs]) == 3 and src[cycle(s, obs)] == rotate(w),
            "Three equal positions",
        )
    require(
        2 * sum(map(norm, src.values())) == 9 * len(initial),
        "Port probability one half",
    )
    for port in (src, rev):
        tests = fourier(s, port)
        require(
            sum(bool(x) for x in tests) == 1
            and tests[1 if port is src else 2]
            == {obs: (3 * a, 3 * b) for obs, (a, b) in port.items()},
            "Repeat port and distinguish root sign",
        )
    for c, a, b in SOURCE:
        new = {}
        for obs, k in src.items():
            require(
                src.get(s.swap(obs, s.path(a, b))) == minus(k), "Colour pair parity"
            )
            add(new, obs, k)
            for u in (a, b):
                add(new, s.swap(obs, s.path(c, u)), minus(k))
        require(
            len(new) == 3 * len(src) and all(norm(v) == 3 for v in new.values()),
            "Regional alternating rate",
        )
        src = new
    require(len(src) == 7776, "Full signed output")
    return src


def spanning(s):
    """Complete the original tree by sorted gateways."""
    tree = s.tree.copy()
    tree.add_nodes_from(s.graph)
    for a, b in s.edges:
        if not nx.has_path(tree, a, b):
            tree.add_edge(a, b)
    require(nx.is_tree(tree) and len(tree) == len(s.graph), "Completed tree")
    return tree


def movement(sites, tree):
    owner = list(range(len(tree)))
    paths = []
    for origin, target in zip(MARKED, sites, strict=True):
        now = owner.index(origin)
        if now != target:
            paths.append(tuple(nx.shortest_path(tree, now, target)))
            owner[now], owner[target] = owner[target], owner[now]
    require(tuple(owner[u] for u in sites) == MARKED, "Overlapping transfers")
    return paths


def move(s, source, sites, tree):
    """Move every assignment on one calendar with no branching on its labels."""
    paths = movement(sites, tree)
    out = {}
    for obs, amplitude in source.items():
        y = obs
        for path in paths:
            y = s.swap(y, path)
        require(
            all(y[0][j] == obs[0][i] for i, j in zip(MARKED, sites, strict=True)),
            "Arrivals",
        )
        require(sum(bool(k) for k in y[0]) == 10, "Return of intermediates")
        out[y] = amplitude
    require(len(out) == len(source), "Whole word is injective")
    return out


def groups(sites):
    return tuple(sites[i : i + 3] for i in (0, 3, 6))


def reading(x, sites):
    triples = groups(sites)
    pos = tuple(next(v for v in g if x[v] in (4, 5)) for g in triples)
    sector, i = record((*pos, sites[-1]), x)
    require(
        all(sum(x[v] in (1, 2, 3) for v in t) == 2 for t in triples), "Region content"
    )
    return pos, sector, i


def cut_test(charges, sites, sector):
    """Only sharp outgoing sums. Check all pair moments and eligible swaps."""
    labels = tuple(sites[:-1])
    triples = groups(sites)
    moments = Counter()
    for a, b in combinations(sites, 2):
        value = F(sum(q[a] * q[b] for q in charges.values()), len(charges))
        kind = (
            "probe"
            if b == sites[-1]
            else "within"
            if any(a in t and b in t for t in triples)
            else "between"
        )
        require(
            value
            == {
                "probe": -sector,
                "within": F(-3 + 2 * sector, 3),
                "between": F(sector - 1, 9),
            }[kind],
            "Pair products of local divergences",
        )
        moments[kind, str(value)] += 1
    # Count all unordered proper splits once by anchoring the first site.
    cuts = [
        {labels[0]} | {u for j, u in enumerate(labels[1:]) if bit >> j & 1}
        for bit in range(255)
    ]
    histogram = Counter()
    for pos, i in charges:
        links = [(u, v) for u, g in zip(pos, triples, strict=True) for v in g if u != v]
        links.extend((pos[i], v) for v in pos if v != pos[i])
        tree = nx.Graph(links)
        require(
            nx.is_tree(tree) and set(tree) == set(labels),
            "Connected eligible exchanges",
        )
        for inside in cuts:
            degree = sum((u in inside) == (v in inside) for u, v in links)
            histogram[degree] += 1
    require(max(histogram) == 7 and sum(histogram.values()) == 81 * 255, "All cuts")
    return {
        "pair_products_by_type_raw": [
            [k, v, n] for (k, v), n in sorted(moments.items())
        ],
        "within_split_degree_histogram": dict(sorted(histogram.items())),
    }


def detector(s, modes, source, sites, sector):
    probe = sites[-1]
    records = Counter()
    shifts = {}
    byword = {}
    digest = sha256()
    for obs, w in source.items():
        x, d, _ = obs
        pos, k, i = reading(x, sites)
        require(
            norm(w) == 3 and shifts.setdefault((pos, k, i), d) == d, "Field classes"
        )
        if k != sector:
            continue
        records[pos, i] += 1
        byword[x] = obs
    require(
        len(byword) == 3888 and set(records.values()) == {48} and len(records) == 81,
        "Uniform conditional words",
    )
    triples = groups(sites)
    charges = {}
    for key, d in sorted(shifts.items()):
        pos, k, i = key
        # The outer cut including all nine is integral regardless of weak position.
        q = modes.c.D @ d + s.q
        expect = np.zeros(len(q), dtype=int)
        expect[list(sites[:-1])] = 1
        for j, u in enumerate(pos):
            expect[u] = -3 * (k if j == i else 1 - k)
        expect[probe] = -3 * k
        require(np.array_equal(q, expect), "Calibrated absolute cuts")
        require(
            sum(q[list(sites[:-1])]) == 3 * k
            and sorted(sum(q[list(g)]) for g in triples)
            == ([-1, -1, 2] if not k else [-1, 2, 2]),
            "Aperture charges",
        )
        if k == sector:
            charges[pos, i] = q
        digest.update(bytes([*pos, k, i, *(v + 128 for v in d)]))
    require(len(shifts) == 162, "All delivered charge records")
    # Fixed lexicographic shortest routes on the enrolled graph.
    results = []
    recovered = nx.Graph()
    recovered.add_nodes_from(sites)
    weak = {}
    colour = []
    norm2 = len(byword)
    copied = Counter()
    for a, b in combinations(sorted(sites), 2):
        path = tuple(min(nx.all_shortest_paths(s.graph, a, b)))
        current = s.current(path)
        count = Counter()
        for x, obs in byword.items():
            i, j = sorted((x[a], x[b]))
            if not (1 <= i <= 3 and 4 <= j <= 5 or (i, j) == (4, 5)):
                continue
            y = list(x)
            y[a], y[b] = x[b], x[a]
            if tuple(y) not in byword:
                continue
            diff = abs(Q[i] - Q[j])
            if not count[diff]:
                require(s.swap(obs, path)[0] == tuple(y), "Terminal whole exchange")
            # Same unobserved assignments, different copies of the opening.
            if x == tuple(y):
                copied["full"] += 1
            minority = 4 + sector
            if next(v for v in sites[:-1] if x[v] == minority) == next(
                v for v in sites[:-1] if y[v] == minority
            ):
                copied["minority_position"] += 1
            if any(
                minority in [x[v] for v in g] and minority in [y[v] for v in g]
                for g in triples
            ):
                copied["minority_group"] += 1
            count[diff] += 1
        if not count:
            continue
        rates = {k: F(n, norm2) for k, n in count.items()}
        val = {k: F(modes.overlap(current * k)["residual_all_n_lower"]) for k in rates}
        score = sum(val[k] * r for k, r in rates.items())
        if 3 in rates:
            require(rates == {3: F(2, 27)}, "Opposite weak outcomes")
            weak[a, b] = val[3]
        else:
            require(sum(rates.values()) == F(2, 3), "A colour and a weak outcome")
            recovered.add_edge(a, b)
            colour.append(score)
        results.append(
            {
                "path": path,
                "weights": {k: str(v) for k, v in rates.items()},
                "visibility_lower": {k: str(v) for k, v in val.items()},
                "score_lower": str(micro(score)),
            }
        )
    parts = sorted(sorted(g) for g in nx.connected_components(recovered))
    require(
        len(weak) == 27
        and len(colour) == 9
        and parts == sorted([sorted(g) for g in triples] + [[probe]]),
        "Recover unnamed groups",
    )
    values = [
        F(2, 3) * sum(weak[tuple(sorted(e))] for e in combinations(pos, 2))
        for pos in product(*triples)
    ]
    Y = sum(values) / len(values)
    X = sum(colour)
    require(
        Y == F(2, 27) * sum(weak.values()) and min(values) > 1,
        "Whole triple correlations",
    )
    require(
        copied["full"] == 0
        and copied["minority_position"] == 4 * norm2
        and copied["minority_group"] == 6 * norm2,
        "Which contacts a copy suppresses",
    )
    require(X + Y > 7, "Exceed the proper-split ceiling")
    return {
        **cut_test(charges, sites, sector),
        "copy_upper": {
            key: copied[key] // norm2
            for key in ("minority_group", "minority_position", "full")
        },
        "sites": sites,
        "probe_lower": sector,
        "charge_records_sha256": digest.hexdigest(),
        "weak_placements": len(records) // 3,
        "words": len(byword),
        "connected": nx.is_connected(s.graph.subgraph(sites[:-1])),
        "paths": results,
        "recovered": parts,
        "min_colour_lower": str(micro(min(colour))),
        "min_weak_placement_lower": str(micro(min(values))),
        "X_lower": str(micro(X)),
        "Y_lower": str(micro(Y)),
        "combined_lower": str(micro(X + Y)),
    }


def run(archive, ldc):
    g = enrollment(archive)
    data = twin.columns(ldc)
    c = Calendar(g, archive)
    modes = Modes(c)
    s = Direct(g, Meter(g), data, HOST, (0, 9))
    src = build(s)
    tree = spanning(s)
    out = {
        "release": "20261203-electric-seams-v1",
        "level1_manifest_sha256": MANIFESTS["level1"],
        "sphere_sha256": c.digest,
        "wasm_sha256": data["wasm_sha256"],
        "reader_sha256": data["reader_sha256"],
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "tree": sorted(tuple(sorted(e)) for e in tree.edges),
        "strict_colour_words": 48,
        "collars": 4,
        "cyclic_ports": ["0", "1/2", "1/2"],
        "local_herald": "1/27",
        "conditional_probe": "1/2",
        "one_root_and_one_probe_given_prepared_tips_and_services": "1/108",
        "field_residual_norm_ceiling": "1/20",
    }
    for sector, sites in enumerate((NEUTRAL, CHARGED)):
        delivered = move(s, src, sites, tree)
        row = detector(s, modes, delivered, sites, sector)
        require(row["connected"], "Selected core geometry")
        row["movement"] = movement(sites, tree)
        row["movement_exchanges"] = sum(2 * len(path) - 3 for path in row["movement"])
        out[("neutral", "positive")[sector]] = row
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--ldc", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    obj = run(args.archive, args.ldc)
    text = json.dumps(obj, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.write:
        path.write_text(text)
    require(path.read_text() == text, "Changed readings")
    for key in ("neutral", "positive"):
        print(
            key, {k: v for k, v in obj[key].items() if k not in ("paths", "movement")}
        )
