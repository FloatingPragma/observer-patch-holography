"""Permitted simultaneous currents and support of a joint exchange reading."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ..released_field.complete_sphere import Meter, enrollment, require
from ..unconditional_breakup.branches import bounds, kernel, sharp_words
from ..unconditional_breakup.measure import ARCHIVE

HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "unconditional_breakup/receipt.json"
HASH = "1c67c57f39b674a50b31d582c60963d7085cdfa6ceb5604110f71f4a735fc6a8"
MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
UNIT = 10**9


def source(archive=None):
    require(sha256(INPUT.read_bytes()).hexdigest() == HASH, "input receipt")
    r = json.loads(INPUT.read_bytes())
    require(r["level1_manifest_sha256"] == MANIFEST, "wrong release")
    copy = HERE.parents[2] / "runs/level1-seed2026120113.npz"
    require(sha256(copy.read_bytes()).hexdigest() == r["sphere_sha256"], "sphere")
    g = nx.Graph()
    g.add_nodes_from(range(80))
    with np.load(copy) as bank:
        peers = bank["neighbors"].tolist()
        links = [
            {v for i, v in enumerate(row) if int(mask) & (1 << i)}
            for row, mask in zip(peers, bank["primary_rows"][:, 7], strict=True)
        ]
        g.add_edges_from(
            (i, j) for i, row in enumerate(links) for j in row if i in links[j]
        )
    require(sorted(g.edges) == list(map(tuple, r["edges"])), "different enrollment")
    if archive:
        require(sorted(enrollment(ARCHIVE).edges) == sorted(g.edges), "archive")
    return r, g


def disjoint(edges):
    """Each nontrivial matching has a unique first edge."""
    yield ()
    for i, e in enumerate(edges):
        left = [p for p in edges[i + 1 :] if not set(e).intersection(p)]
        for rest in disjoint(left):
            yield (e,) + rest


def group(layout):
    """Output block and map from its canonical order to source slots."""
    triples = sorted(tuple(sorted(layout[k : k + 3])) for k in range(0, 9, 3))
    block = sum(triples, ()) + (layout[-1],)
    return block, tuple(layout.index(i) for i in block)


def adjacency(words):
    return [
        tuple(j for j, r in enumerate(words) if sum(x != y for x, y in zip(q, r)) == 2)
        for q in words
    ]


def schedules(g, sites, mobile):
    edges = [
        e
        for e in sorted(g.edges)
        if set(e).intersection(sites) and (mobile or sites[-1] not in e)
    ]
    for moves in disjoint(edges):
        swap = dict(moves)
        swap.update((b, a) for a, b in moves)
        layout = tuple(swap.get(x, x) for x in sites)
        if not nx.is_connected(g.subgraph(layout[:9])):
            yield moves, group(layout)


def prices(g, m, record, words):
    r = F(record["residual_radius"])
    each = [bounds(g, m, record["sites"], q, r)[1] for q in words]
    return {edge: tuple((UNIT * x[edge][0]) // 1 for x in each) for edge in g.edges}


def paths(g, records, mobile, words, costs):
    blocks = defaultdict(dict)
    count = 0
    index = {q: i for i, q in enumerate(words)}
    maps = {}
    for moves, (block, order) in schedules(g, records["sites"], mobile):
        count += 1
        if order not in maps:
            maps[order] = [index[tuple(q[i] for i in order)] for q in words]
        dest = blocks[block]
        for j, values in zip(
            maps[order], zip(*(costs[e] for e in moves), strict=True), strict=True
        ):
            v = sum(values)
            if j not in dest or v < dest[j]:
                dest[j] = v
    return blocks, count


def partitions(xs):
    from itertools import combinations

    if not xs:
        yield ()
        return
    for pair in combinations(xs[1:], 2):
        for rest in partitions(tuple(i for i in xs[1:] if i not in pair)):
            yield (xs[0], *pair, *rest)


def regroup_index(words):
    idx = defaultdict(list)
    for k, order in enumerate(partitions(tuple(range(9)))):
        p = [order.index(i) for i in range(9)]
        for j, q in enumerate(words):
            idx[tuple(q[i] for i in p)].append((k, j))
    return idx


def aggregate(blocks, words, cap, maps):
    sites = defaultdict(set)
    for b, vals in blocks.items():
        key = tuple(sorted(b[:9])) + (b[9],)
        order = [b.index(i) for i in key[:9]]
        for j, v in vals.items():
            if v <= cap:
                sites[key].add(tuple(words[j][i] for i in order))
    out = set()
    for key, qs in sites.items():
        seen = defaultdict(set)
        for q in qs:
            for k, j in maps[q]:
                seen[k].add(j)
        for s in seen.values():
            if s:
                out.add(tuple(sorted(s)))
    return out


def certificate(vertices, adjacency, bound):
    """A positive integer witness on each component. No spectral rounding."""
    neighbors = {i: tuple(j for j in adjacency[i] if j in vertices) for i in vertices}
    v = dict.fromkeys(vertices, 1)
    for step in range(160):
        w = {i: sum(v[j] for j in neighbors[i]) for i in vertices}
        if all(bound.denominator * w[i] <= bound.numerator * v[i] for i in vertices):
            return step
        v = {i: v[i] + w[i] for i in vertices}
    raise ValueError("No certificate for the proposed score bound")


def sharp(record, words, mode, graph):
    """Terminal charge-word collisions on the previously saved routes."""
    ys = defaultdict(list)
    for j, row in enumerate(record["rows"]):
        arm = row[mode]
        if "final" not in arm:
            continue
        block, p = group(tuple(arm["final"]))
        end = tuple(row["q"][t] for t in p)
        out = words.index(end)
        cost = F(arm.get("upper", ["0"])[-1])
        require(cost <= 0, "route")
        ys[block, out].append((j, cost))
    require(max(map(len, ys.values())) == 2, "unexpected multiplicity")
    pairs = []
    for (b, h), inputs in ys.items():
        if len(inputs) == 2:
            (a, u), (d, v) = sorted(inputs, key=lambda z: z[1])
            require(
                u < 0 and v == 0 and record["rows"][d][mode]["fate"] == "zero",
                "work signs",
            )
            pairs.append(
                dict(
                    saving_word=a,
                    zero_word=d,
                    saving_at_least_raw=int(-u * UNIT),
                    output=b,
                    charges=words[h],
                )
            )
    count = 0
    # Both directions counted. Give each output the number of sharp inputs
    # that reached it, with Cauchy and AM-GM allowing perfect overlap.
    for (b, h), inputs in ys.items():
        for k in graph[h]:
            if (b, k) in ys:
                count += len(inputs)
    # The bound using counts above assumes a classical mixture over inputs.
    # A general surviving coherent control may have different probabilities.
    supports = defaultdict(list)
    for b, h in ys:
        supports[b].append(h)
    rounds = max(certificate(y, graph, F(6)) for y in supports.values())
    return dict(
        splits=sum(map(len, ys.values())),
        outputs=len(ys),
        collisions=pairs,
        score_upper=6,
        rounds=rounds,
        mixture_AMGM_numerator=count,
    )


def spent(g, m, record, words):
    """The measured terminal words after one fixed 11-to-8 transfer."""
    sites = record["sites"]
    layout = tuple(8 if i == 11 else i for i in sites)
    require(
        8 not in sites and not nx.is_connected(g.subgraph(layout[:9])),
        "fixed departure",
    )
    block, order = group(layout)
    require(len({tuple(q[i] for i in order) for q in words}) == 81, "word collision")
    r = F(record["residual_radius"])
    bands = [bounds(g, m, sites, q, r)[1][8, 11] for q in words]

    def interval(measure):
        return [int((UNIT * measure(row)) // 1) for row in zip(*bands)]

    # Outward rounding on the upper endpoint.
    peak = interval(max)
    mean = interval(lambda row: sum(row) / 81)
    peak[1] += 1
    mean[1] += 1
    return dict(output=block, peak_raw=peak, mean_raw=mean)


def run(archive=False):
    data, g = source(archive)
    require(kernel() == 36, "exchange kernel")
    m = Meter(g)
    summary = dict(
        release=data["release"],
        manifest=MANIFEST,
        sphere=data["sphere_sha256"],
        source=HASH,
        work_units=UNIT,
    )
    for i, name in enumerate(("neutral", "positive")):
        record = data[name]
        words = list(sharp_words(i))
        require(list(map(tuple, (r["q"] for r in record["rows"]))) == words, "order")
        graph = adjacency(words)
        require(all(len(n) == 8 for n in graph), "detector")
        costs = prices(g, m, record, words)
        maps = regroup_index(words)
        require(sum(map(len, maps.values())) == 280 * 81, "regrouping")
        ans = dict(fixed_departure=spent(g, m, record, words))
        for mode in ("pinned", "mobile"):
            blocks, count = paths(g, record, mode == "mobile", words, costs)
            require(all(len(d) == 81 for d in blocks.values()), "no-cap control")
            ans[mode] = dict(
                split_matchings=count,
                transported_groups=len(blocks),
                prior_routes=sharp(record, words, mode, graph),
            )
        tests = []
        for cap, limit in (
            (1000, (5080, 6425)[i]),
            ((50000000, 20000000)[i], (6860, 6770)[i]),
        ):
            bound = F(limit, 1000)
            supports = aggregate(blocks, words, cap, maps)
            rounds = max(certificate(h, graph, bound) for h in supports)
            tests.append(
                dict(
                    allowance_raw=cap,
                    score_upper=str(bound),
                    distinct_nonempty_supports=len(supports),
                    rounds=rounds,
                )
            )
        ans["any_regrouping_including_mobile"] = tests
        summary[name] = ans
    return summary


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", action="store_true")
    p.add_argument("--create", action="store_true")
    args = p.parse_args()
    text = json.dumps(run(args.archive), indent=2) + "\n"
    path = HERE / "receipt.json"
    if args.create:
        with path.open("x") as f:
            f.write(text)
    else:
        require(path.read_text() == text, "coherent split receipt mismatch")
    for k in ("neutral", "positive"):
        print(k, json.loads(text)[k]["any_regrouping_including_mobile"])
