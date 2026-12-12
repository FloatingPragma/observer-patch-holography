"""Control the same negative stock's field clock without replacing the source or the receiver."""

from argparse import ArgumentParser
from collections import defaultdict
from cmath import exp
from fractions import Fraction as F
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess

import networkx as nx

from ..weak_reactions.cascade import CAMERA, RUNS, local_rows, records
from ..release_energy.chart import Patch, key

HERE = Path(__file__).resolve().parent
H, P = 1569210591, 1569210589
A, B = 1569210588, 1569210590
X, Y = 1569210548, 1569210551
LOWERS = (1569210585, 1569210615)
BLANKS = (1569210583, 1569210609)


def fixture(graph, odd):
    # Connected tree routes. Keep the archived strict source, unopened leaf stocks
    # and controls. Every owner that could change a primary service is included.
    distance = nx.single_source_shortest_path_length(graph, H, 9)
    sub = graph.subgraph(distance)
    tree = nx.bfs_tree(sub, H, sort_neighbors=sorted)
    assert tree.has_edge(X, Y)
    fixed = [H, P, A, B, X, Y, *BLANKS]
    if not odd:
        fixed.extend(LOWERS)
    initial = {x: graph.nodes[x]["opening"] for x in fixed}
    assert list(initial.values()) == [6, 5, 1, 1, 0, 6, 4, 0] + ([] if odd else [5, 5])
    if odd:
        initial[P] = 0
    positive = sorted(
        (x for x in sub if x not in fixed and graph.nodes[x]["opening"] in [1, 2, 3]),
        key=lambda x: (distance[x], x),
    )
    references = positive[: 4 if odd else 13]
    assert len(references) == (4 if odd else 13)
    # Calibrate triples at identical electrical charge. The isolated colour outside
    # the first complete groups balances the two archived +1 leaf readings.
    for i, x in enumerate(references):
        initial[x] = i % 3 + 1
    guard = {y for x, t in initial.items() if t in (6, 0) for y in graph[x]}
    sites = {y for x in (set(initial) | guard) for y in nx.shortest_path(tree, H, x)}
    edges = sorted(key(x, y) for x, y in sub.subgraph(sites).edges)

    def transpose(x, y):
        path = nx.shortest_path(tree.to_undirected(), x, y)
        first = list(zip(path, path[1:]))
        return first + first[-2::-1]

    if odd:
        paths = dict(one=transpose(A, X), two=transpose(B, Y))
        routes = {"separated_pair": ["one", "two"]}
    else:
        paths = dict(
            deliver_U_or_L=transpose(H, X),
            deliver_other=transpose(P, Y),
            left_neutral=transpose(A, BLANKS[0]),
            right_empty=transpose(B, BLANKS[1]),
            left_negative=transpose(A, LOWERS[0]),
            right_negative=transpose(B, LOWERS[1]),
        )
        routes = {
            left + right: ["deliver_U_or_L", "deliver_other"]
            + [v for v in [x, y] if v is not None]
            for left, x in zip("CUL", [None, "left_neutral", "left_negative"])
            for right, y in zip("CVL", [None, "right_empty", "right_negative"])
        }
    return dict(
        opening=[[x, initial.get(x, 4)] for x in sorted(sites)],
        references=references,
        edges=edges,
        tree=list(nx.bfs_edges(tree.subgraph(sites), H)),
        central=[H, P],
        leaves=[A, B],
        schedule=sorted((sub[x][y]["rank"], x, y) for x, y in edges),
        paths=paths,
        routes=routes,
        copies=16 if odd else 4,
        birthRanks=[6, 31] if odd else [6],
    )


def clock(rate):
    def read(n):
        angle = float(rate * n)
        return [
            round((1 + math.cos(angle)) / 2, 12),
            round((1 + math.sin(angle)) / 2, 12),
        ]

    return {n: read(n) for n in [1, 5, 11, 23]}


def analyzer(groups, ticks, copy):
    # Keep every input coin. Compare the two sharp configurations after undoing
    # the field difference, once in each interferometer quadrature.
    probability = [0.0, 0.0]
    for pair in groups.values():
        values = [
            pair[k][0] * exp(-1j * ticks * pair[k][1]["cost"] / 108) for k in (4, 5)
        ]
        for i, phase in enumerate([1, 1j]):
            intensity = 2 if copy else abs(values[0] - phase * values[1]) ** 2
            probability[i] += intensity / (4 * len(groups))
    return probability


def detector(settings, phase):
    from numpy.random import Generator, PCG64

    size = 2**18
    seed = 20261212
    rng = Generator(PCG64(seed))
    # 18 settings quadratures, 2 copied-path controls and 2 switched predictions.
    p = math.sqrt(math.log(2 * 22 / 0.01) / (2 * size))
    means = {k: v["cosine_sine_hits"][5] for k, v in settings.items()}
    means.update(copied=[0.5, 0.5], switched=clock(phase)[1])
    draws = {k: [int(rng.binomial(size, x)) for x in row] for k, row in means.items()}

    def distance(k, j):
        return max(abs(x - y) / size for x, y in zip(draws[k], draws[j]))

    assert all(
        abs(draws[k][i] / size - v) <= p
        for k, row in means.items()
        for i, v in enumerate(row)
    )
    for k, data in settings.items():
        for j, other in settings.items():
            if data["work"] != other["work"]:
                assert distance(k, j) > 2 * p
        assert distance(k, "copied") > 2 * p
    return dict(
        seed=seed,
        count_per_arm=size,
        joint_99pct_half_width=round(p, 9) + 1.0e-9,
        exposure=5,
        switched_exposure=13,
        simulated_cosine_sine_hits=draws,
    )


def replay(collider, graph, digests, odd):
    setup = fixture(graph, odd)
    native = json.loads(
        subprocess.check_output(
            ["node", HERE / "replay.mjs", collider], input=json.dumps(setup).encode()
        )
    )
    assert native["wasm"] == digests["wasm"] and native["reader"] == digests["reader"]
    branches = native.pop("branches")
    assert len(branches) == setup["copies"]
    probability = F(sum(b["sign"] ** 2 for b in branches), setup["copies"])
    assert probability == 1
    contrasts = {}
    for title in setup["routes"]:
        groups = defaultdict(dict)
        for item in branches:
            row = item["settings"][title]
            h, p, a, b = row["levels"]
            assert {h, p} == {4, 5}
            code = (tuple(map(tuple, item["coins"])), a, b)
            assert h not in groups[code]
            groups[code][h] = item["sign"], row
        rates = set()
        for code, pair in groups.items():
            sa, charged = pair[5]
            sb, neutral = pair[4]
            assert sa == -sb
            x, y = [r["flux"][0] for r in (charged, neutral)]
            assert x == y - 3
            matter = {
                u
                for (u, v), (_, w) in zip(charged["recorded"], neutral["recorded"])
                if v != w
            }
            assert matter == {H, P}
            changed = [
                e
                for e, v, w in zip(
                    setup["edges"], charged["fieldReadings"], neutral["fieldReadings"]
                )
                if v != w
            ]
            assert changed == [key(H, P)]
            assert charged["cost"] - neutral["cost"] == x * x - y * y
            rates.add((y, x, F(x * x - y * y, 108)))
        ((neutral, charged, rate),) = rates
        for t, expected in clock(rate).items():
            assert (
                max(abs(x - y) for x, y in zip(analyzer(groups, t, False), expected))
                < 1e-10
            )
            assert analyzer(groups, t, True) == [0.5, 0.5]
        contrasts[title] = dict(
            bridge_thirds=[neutral, charged],
            work=str(3 * rate),
            phase_per_record=str(rate),
            matched_cohorts=len(groups),
            cosine_sine_hits=clock(rate),
        )
        if odd:
            # Both leaf orientations give the same exterior and whole energy.
            for (coins, a, b), pair in groups.items():
                for h, (s, row) in pair.items():
                    other, peer = groups[coins, b, a][h]
                    assert s == -other and row["cost"] == peer["cost"]
                    assert {a, b} == {4, 5}
                    changed = [
                        e
                        for e, v, w in zip(
                            setup["edges"], row["fieldReadings"], peer["fieldReadings"]
                        )
                        if v != w
                    ]
                    assert sorted(changed) == sorted([key(H, A), key(H, B)])
    return dict(**native, settings=contrasts, preparation=setup)


def run(args):
    raw = (args.collider / CAMERA).read_bytes()
    history = json.loads((HERE.parent / "defect_histories/readings.json").read_bytes())
    assert sha256(raw).hexdigest() == history["digests"]["camera"]
    rows = json.loads(raw)["nodes"]
    if args.archive:
        local_rows(args.archive, rows)
    by_site = {r[0]: r for r in rows}
    graph = records(rows)[0]
    # Require all three slots accounted for, including unenrolled neighbours.
    twins = []
    for x in graph:
        if None in by_site[x][4] or graph.degree(x) != 3:
            continue
        leaves = sorted(
            y for y in graph[x] if None not in by_site[y][4] and graph.degree(y) == 1
        )
        if len(leaves) >= 2:
            twins.append([x, *leaves])
    assert twins == [[H, A, B]] and set(graph[H]) == {A, B, P}
    assert by_site[X][6][by_site[X][4].index(Y)] >> 4 == 1
    assert graph[X][Y]["rank"] == 6 and graph[H][P]["rank"] == 31
    assert by_site[H][6][by_site[H][4].index(P)] >> 4 == 0
    # Every closed face uses these links with zero signed multiplicity. A
    # proof from leaf incidence works regardless of unobserved exterior wiring.
    patch = Patch(rows, H)
    for x, y in [(H, A), (H, B), (H, P)]:
        assert patch.adjacent[x, y] == patch.adjacent[y, x]
    a = replay(args.collider, graph, history["digests"], False)
    b = replay(args.collider, graph, history["digests"], True)
    settings = a["settings"]
    assert [settings[t]["work"] for t in ["UV", "LV", "LL"]] == ["1/4", "3/4", "5/4"]
    assert settings["CC"]["work"] == "-1/12"
    assert len({t["work"] for t in settings.values()}) == 6
    assert b["settings"]["separated_pair"]["work"] == settings["UL"]["work"]
    # Delayed command with a return to the same leaf readings on each copy.
    # The total duration is fixed and the H-P stock pair is never replaced.
    sequence = [("UV", 4), ("LV", 3), ("LL", 2), ("CC", 4)]
    phase = sum(F(settings[t]["phase_per_record"]) * n for t, n in sequence)
    return dict(
        release=history["release"],
        manifests=RUNS,
        digests=history["digests"],
        detector=detector(settings, phase),
        camera_hubs_with_two_complete_leaves=twins,
        archived_source=[X, Y],
        archived_source_rank=6,
        entrance_rank=31,
        archived_openings={
            x: graph.nodes[x]["opening"] for x in [A, B, H, P, X, Y, *LOWERS, *BLANKS]
        },
        source_transfer=a,
        entrance_birth=b,
        marked_either_position_cosine_sine=["1/2", "1/2"],
        split_leaf_odd_after_any_wait="1",
        split_leaf_odd_with_charge_copy="1/2",
        switched_comparison=dict(
            sequence=sequence, total_phase=str(phase), cosine_sine_hits=clock(phase)[1]
        ),
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = json.dumps(run(args), indent=2) + "\n"
    if args.verify:
        assert output == (HERE / "readings.json").read_text()
        print(
            "Verified native births, charge transfer, two-leaf controls and signed work."
        )
    else:
        print(output, end="")
