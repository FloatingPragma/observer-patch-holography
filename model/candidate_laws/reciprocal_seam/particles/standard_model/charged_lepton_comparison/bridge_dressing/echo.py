"""Five bridge work comparisons with interleaved booked permutations and a sixth weak probe."""

from argparse import ArgumentParser
from cmath import exp
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path
import subprocess

import networkx as nx
import numpy as np
import sympy as sp

from ..release_energy.chart import key
from ..release_energy.survival import certify
from ..weak_reactions.cascade import CAMERA, RUNS, local_rows, records
from .measure import CHARGE, NEUTRAL, HERE, LOWER_WORDS, WORDS, integer


LINE = [1569403121, 1569403132, 1569403135, 1569403133, 1569403125, 1569403127]
LEAF = 1569403126
GUARD = 1569393223
# Destination of each original label at each exposure.
POSITIONS = [
    [0, 1, 2, 3, 4],
    [1, 3, 4, 2, 0],
    [2, 4, 1, 0, 3],
    [3, 2, 0, 4, 1],
    [4, 0, 3, 1, 2],
]
TURN = [3, 4, 2, 1, 0]
SAMPLES = 2**18
SEED = 2026120202


def design():
    for i in range(5):
        assert sorted(p[i] for p in POSITIONS) == list(range(5))
    for i, j in combinations(range(5), 2):
        assert sum(abs(p[i] - p[j]) for p in POSITIONS) == 10
        assert sum(min(p[i], p[j]) for p in POSITIONS) == 5
    # For a common delay on the two complete sectors, every station has
    # sum of squared distances to the centre 2n. If k are end visits,
    # it follows that 3k>=n and 2k<=n. Count the end slots on all labels.
    bounds = {}
    for n in range(1, 6):
        low, high = (n + 2) // 3, n // 2
        assert (5 * low <= 2 * n <= 5 * high) == (n == 5)
        bounds[n] = [low, high, 2 * n]
    return bounds


def fixture(args):
    raw = (args.collider / CAMERA).read_bytes()
    history = json.loads((HERE.parent / "defect_histories/readings.json").read_bytes())
    assert sha256(raw).hexdigest() == history["digests"]["camera"]
    camera = json.loads(raw)["nodes"]
    if args.archive:
        local_rows(args.archive, camera)
    by_site = {row[0]: row for row in camera}
    g, _, _, _ = records(camera)
    five = json.loads((HERE.parent / "independent_energy/five.json").read_bytes())
    assert RUNS[five["run"]] == five["manifest_sha256"]
    path = five["path"]
    refs = five["references"]
    c = path[2]
    assert [g.nodes[v]["opening"] for v in path] == [0, 6, 0, 6, 0]
    assert set(g[path[1]]) == {path[0], path[2], GUARD}
    assert set(g[path[3]]) == {path[2], path[4], refs[0]}
    # Verify the entire distal tree, including possible gateways, before
    # claiming that any signed face vanishes on its links.
    distal = nx.path_graph(LINE)
    distal.add_edge(LINE[1], LEAF)
    for x in LINE[1:] + [LEAF]:
        assert None not in by_site[x][4] and set(g[x]) == set(distal[x])
    block = path + LINE + refs + [GUARD, LEAF]
    assert len(set(block)) == len(block)
    arbor = nx.bfs_tree(g, c, sort_neighbors=sorted)
    sites = {v for x in block for v in nx.shortest_path(arbor, c, x)}
    tree = list(nx.bfs_edges(arbor.subgraph(sites), c))
    assert all((a, b) in tree for a, b in zip(LINE, LINE[1:]))
    assert (LINE[1], LEAF) in tree
    edges = sorted(key(x, y) for x, y in g.subgraph(sites).edges)
    schedule = []
    for x, y in edges:
        if x in path and y in path and path.index(x) > path.index(y):
            x, y = y, x
        t = g[x][y]["rank"]
        i = by_site[x][4].index(y)
        j = by_site[x][5][i]
        assert by_site[y][4][j] == x and by_site[y][5][j] == i
        assert by_site[x][7][i] == by_site[y][7][j] == t
        assert by_site[x][8][i] == -by_site[y][8][j]
        schedule.append((t, x, y))
    payload = dict(
        chain=path,
        line=LINE,
        leaf=LEAF,
        reference=refs,
        guard=GUARD,
        tree=tree,
        edges=edges,
        schedule=sorted(schedule),
        words=WORDS,
        transforms=[[p.index(i) for i in range(5)] for p in POSITIONS],
        terminal=[TURN.index(i) for i in range(5)],
    )
    native = json.loads(
        subprocess.check_output(
            ["node", HERE / "echo.mjs", args.collider],
            input=json.dumps(payload).encode(),
        )
    )
    assert all(native[k] == history["digests"][k] for k in ("wasm", "reader"))
    assert native["launch"] == five["collider"]["balanced"]["launches"]
    return history, payload, native


def arms(native):
    raw = sp.Matrix([r["conditional_amplitudes_times_two"] for r in native["launch"]]).T
    a, b, c = raw.columnspace()
    tags = sp.Matrix.hstack(2 * a + b, b, 2 * c + b)
    assert tags.T * tags == sp.diag(12, 4, 12)
    L = sp.Matrix([[int(i in pair) for pair in LOWER_WORDS] for i in range(5)])
    assert L * tags == sp.zeros(5, 3)
    # Independently check the minimum support for an arbitrary doublet.
    # A four-cycle and the complementary six words attain two disjoint
    # supports if an external diagonal instrument distinguishes their sets.
    triples = list(combinations(range(10), 3))
    assert len(triples) == 120 and all(L[:, p].rank() == 3 for p in triples)
    cycle = [(0, 1), (1, 2), (2, 3), (0, 3)]
    for use in (True, False):
        indices = [i for i, p in enumerate(LOWER_WORDS) if (p in cycle) == use]
        kernel = L[:, indices].nullspace()
        assert len(kernel) == 1 and all(kernel[0])
    identity = sp.eye(20)
    X = identity[:, CHARGE] * tags
    Y = identity[:, NEUTRAL] * tags
    # These are ordinary six-site exchanges carrying their bridge shifts.
    swaps = []
    for j in range(5):
        table = [r[j] for r in native["probes"]]
        S = identity[:, table]
        assert S.T == S and S * S == identity
        for i, w in enumerate(WORDS):
            assert WORDS[table[i]] == tuple(sorted({j: 5, 5: j}.get(t, t) for t in w))
        swaps.append(S)
    P = (5 * identity - sum(swaps, sp.zeros(20))) / 2
    assert P * (X + Y) == X + Y and P * (X - Y) == 2 * (X - Y)
    # A control swaps the terminal positions through a four-cycle.
    table = native["terminalMap"]
    for i, w in enumerate(WORDS):
        assert WORDS[table[i]] == tuple(sorted((TURN + [5])[t] for t in w))
    R = identity[:, table]
    A = sp.Matrix([[0, 0, -1], [0, -1, 0], [1, 0, 0]])
    assert R * X == X * A and R * Y == Y * A
    assert set(A.eigenvals()) == {-1, sp.I, -sp.I}
    overlap = [i for i in range(10) if all(tags.row(i))]
    assert len(overlap) == 4
    return (
        tags,
        L,
        dict(
            tag_numerators=integer(tags),
            probe_action_energies=["1", "2"],
            terminal_matrix=integer(A),
            terminal_factors=["-1", "+i", "-i"],
            common_upper_pairs=[LOWER_WORDS[i] for i in overlap],
        ),
    )


def work(native):
    plain, control = [], []
    for i, w in enumerate(WORDS):
        first, second = [], []
        for n, (block, side) in enumerate(
            zip(native["blocks"][i], native["side"][i], strict=True)
        ):
            at = tuple(sorted((POSITIONS[n] + [5])[j] for j in w))
            assert WORDS[block["pos"]] == at
            flux = [3 * sum(k not in at for k in range(j + 1, 6)) for j in range(5)]
            assert block["flux"] == flux
            assert side == flux[0] - 1
            first.append(F(sum(x * x for x in flux), 36))
            second.append(first[-1] + F(side**2 - flux[0] ** 2, 36))
        plain.append(first)
        control.append(second)
    for j in CHARGE + NEUTRAL:
        for k, which in enumerate((CHARGE, NEUTRAL)):
            if j not in which:
                continue
            assert sum(plain[j]) == [F(15), F(95, 4)][k]
            assert sum(control[j]) - sum(plain[j]) == [F(-67, 36), F(-73, 36)][k]
    return plain, control


def compare_delays(tags, L, arm):
    phase = [sum(x) / 3 for x in arm]
    delta = phase[NEUTRAL[0]] - phase[CHARGE[0]]
    meter = dict(
        charged_radians=str(phase[CHARGE[0]]),
        neutral_radians=str(phase[NEUTRAL[0]]),
        relative_radians=str(delta),
        mean_work_gap=str(3 * delta / 5),
    )
    for sector, ids in (("charged", CHARGE), ("neutral", NEUTRAL)):
        assert len({phase[i] for i in ids}) == 1
        values = [arm[i][0] for i in ids]
        # A second complete weak test with no intervening booking.
        residual = certify(np.array(L, dtype=int), [t / 3 for t in values])

        def probabilities(repeats):
            return [
                round(
                    abs(
                        sum(
                            complex(q * q / v.dot(v))
                            * exp(-1j * float(t / 3) * repeats)
                            for q, t in zip(v, values, strict=True)
                        )
                    )
                    ** 2,
                    12,
                )
                for v in tags.columnspace()
            ]

        meter[sector] = dict(
            bridge_work_on_first_record=list(map(str, values)),
            unbooked_one_record_stacked_left_inverse_residual_below=residual,
            static_same_tag_one=probabilities(1),
            static_same_tag_five=probabilities(5),
            echo_same_tag="1",
        )
    return delta, meter


def detector(tags, panels):
    # First and inverse half pulses in each paired tag subspace. Sum the
    # transmitted charged component once per word, keeping the comparison
    # coherent until the output.
    rng = np.random.default_rng(SEED)
    hits = []

    def draw(p):
        return int(rng.binomial(SAMPLES, p))

    for label, (phase, arm) in panels.items():
        for turns in (1, 2):
            for reference in (1, 1j):
                target = abs(1 + reference * exp(-1j * float(phase * turns))) ** 2 / 4
                for v in tags.columnspace():
                    A = sum(
                        complex(q * q / v.dot(v))
                        * exp(-1j * float(sum(arm[i]) * turns / 3))
                        for q, i in zip(v, CHARGE, strict=True)
                    )
                    B = sum(
                        complex(q * q / v.dot(v))
                        * exp(-1j * float(sum(arm[i]) * turns / 3))
                        for q, i in zip(v, NEUTRAL, strict=True)
                    )
                    assert abs(abs(A + reference * B) ** 2 / 4 - target) < 1e-13
                    copied = (abs(A) ** 2 + abs(reference * B) ** 2) / 4
                    assert abs(copied - 0.5) < 1e-13
                hits.append(
                    dict(
                        setting=label,
                        cycles=turns,
                        quadrature="sin" if reference == 1j else "cos",
                        probability=round(target, 12),
                        hits=draw(target),
                    )
                )
    hits.append(
        dict(setting="copy probe before inverse", probability=0.5, hits=draw(0.5))
    )
    radius = math.sqrt(math.log(2 * len(hits) / 0.01) / (2 * SAMPLES))
    assert all(abs(x["hits"] / SAMPLES - x["probability"]) < radius for x in hits)
    for i in (1, 3):
        assert abs(hits[i]["hits"] - hits[i + 4]["hits"]) / SAMPLES > 2 * radius
    return dict(
        seed=SEED,
        trials_per_setting=SAMPLES,
        simultaneous_radius_99=round(radius, 12),
        draws=hits,
    )


def run(args):
    bounds = design()
    history, setup, native = fixture(args)
    tags, L, observed = arms(native)
    plain, control = work(native)
    d1, first = compare_delays(tags, L, plain)
    d2, second = compare_delays(tags, L, control)
    assert d1 == F(35, 12) and d2 == F(103, 36)
    return dict(
        release=history["release"],
        manifests=RUNS,
        digests=history["digests"],
        c4=dict(h="1/3", action_unit=18),
        label_positions_by_exposure=POSITIONS,
        end_visit_bounds_and_available=bounds,
        charged_order=LOWER_WORDS,
        setup=setup,
        observed=observed,
        vacant_side=first,
        positive_side=second,
        detector=detector(tags, {"vacant": (d1, plain), "positive": (d2, control)}),
        collider=native,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--verify", action="store_true")
    cfg = cli.parse_args()
    generated = json.dumps(run(cfg), indent=2) + "\n"
    if cfg.verify:
        assert generated == (HERE / "echo.json").read_text()
        print("Verified five-record bridge echo and both arms of the weak comparison.")
    else:
        print(generated, end="")
