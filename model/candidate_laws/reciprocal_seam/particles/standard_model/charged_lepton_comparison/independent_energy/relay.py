"""Three stationary two-dimensional weak readings on a tree with six neutral relays."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import subprocess

import networkx as nx
import sympy as sp

from ..weak_reactions.cascade import CAMERA, RUNS, local_rows, records

HERE = Path(__file__).resolve().parent
SITES = [
    1569391614,
    1569391557,
    1569391556,
    1569391567,
    1569391612,
    1569391578,
    1569391573,
]
RELAYS = [1569391602, 1569391559, 1569391565, 1569391615, 1569391601, 1569391606]
DONORS = [1569391603, 1569391613, 1569391609, 1569391611]
FORK = [(0, 1), (1, 2), (1, 3), (0, 4), (4, 5), (4, 6)]
PAIRS = list(combinations(range(7), 2))
TRIPLES = list(combinations(range(7), 3))
FLAGS = [(0, 0), (0, 1), (1, 1)]
IDENTITY = sp.eye(35)


def route(collider, archive):
    camera = (collider / CAMERA).read_bytes()
    formed = json.loads(camera)["nodes"]
    if archive:
        local_rows(archive, formed)
    graph = records(formed)[0]
    rows = {row[0]: row for row in formed}
    core = SITES + RELAYS
    auxiliary = core + DONORS
    assert len(set(auxiliary)) == 17
    hub = SITES[0]
    tree = nx.Graph()
    physical, offsets, distal = [], [], []
    for (a, b), relay in zip(FORK, RELAYS, strict=True):
        stem = a == 0
        physical.extend([(SITES[a], relay), (relay, SITES[b])])
        offsets.extend([5, 4] if stem else [2, 1])
        distal.extend([list(range(b, b + 3)) if stem else [b]] * 2)
    tree.add_edges_from(physical)
    donors = [(RELAYS[0], DONORS[0]), (RELAYS[3], DONORS[1]), (DONORS[2], DONORS[3])]
    tree.add_edges_from([*donors, (hub, DONORS[2])])
    assert nx.is_tree(tree)
    for a, b in tree.edges:
        assert graph.has_edge(a, b)
    for a, b in donors:
        assert graph.nodes[a]["opening"] == 6 and graph.nodes[b]["opening"] == 0
        assert rows[a][6][rows[a][4].index(b)] >> 4 == 1
        assert rows[b][6][rows[b][4].index(a)] >> 4 == 1
        assert rows[a][8][rows[a][4].index(b)] == -rows[b][8][rows[b][4].index(a)]
    assert graph.nodes[hub]["opening"] == 0 and graph.nodes[SITES[1]]["opening"] == 5
    distance = nx.single_source_shortest_path_length(graph, hub)
    refs = [
        x
        for x in sorted(distance, key=lambda x: (distance[x], x))
        if x not in auxiliary and graph.nodes[x]["q"] == 1
    ][:12]
    # Route every positive third outside the twelve active links. The order fixes ties.
    outside = graph.copy()
    outside.remove_edges_from(physical)
    targets = [hub, hub, *RELAYS, SITES[2], SITES[3], SITES[5], SITES[6]]
    remaining = set(refs)
    paths = []
    for target in targets:
        available = nx.bfs_tree(outside, target, sort_neighbors=sorted)
        dist = nx.single_source_shortest_path_length(available, target)
        chosen = min(remaining, key=lambda x: (dist[x], x))
        paths.append(nx.shortest_path(available, target, chosen)[::-1])
        remaining.remove(chosen)
    assert not remaining
    # Off-path contacts see a prepared upper or a colour. Use every incident appointment.
    initial = {x: 4 for x in auxiliary}
    initial[hub] = 0
    initial[SITES[1]] = 5
    for a, b in donors:
        initial[a], initial[b] = 6, 0
    for i, ref in enumerate(refs):
        initial[ref] = 1 + i % 3
    contacts = set(tree.edges)
    for path in paths:
        contacts.update(zip(path, path[1:]))
    schedule = {}
    for x in auxiliary:
        assert all(y is not None for y, r in zip(rows[x][4], rows[x][7]) if r)
        for y in graph[x]:
            a, b = sorted((x, y))
            if (b, a) in donors:
                a, b = b, a
            schedule[a, b] = graph[a][b]["rank"]
            contacts.add((a, b))
    edges = sorted({tuple(sorted(edge)) for edge in contacts})
    for a, b in edges:
        initial.setdefault(a, 4)
        initial.setdefault(b, 4)
    assert all(graph.has_edge(*edge) for edge in edges)
    scheduled = sorted([rank, a, b] for (a, b), rank in schedule.items())
    strict = sorted([graph[a][b]["rank"], a, b] for a, b in donors)
    assert [r for r, _, _ in strict] == [7, 24, 25]
    transfers = [
        (SITES[1], SITES[3]),
        (RELAYS[0], SITES[1]),
        (DONORS[0], SITES[2]),
        (RELAYS[3], SITES[4]),
        (DONORS[1], SITES[5]),
        (DONORS[2], SITES[0]),
        (DONORS[3], SITES[6]),
        (DONORS[2], DONORS[3]),
    ]
    reservoir = 1569391608
    assert initial[reservoir] == 4 and graph.has_edge(reservoir, DONORS[3])
    return dict(
        release="20261203-electric-seams-v1",
        manifests=RUNS,
        camera_sha256=sha256(camera).hexdigest(),
        sites=SITES,
        relays=RELAYS,
        logical_edges=FORK,
        physical=physical,
        offsets=offsets,
        distal=distal,
        reference_owners=refs,
        reference_paths=paths,
        edges=edges,
        opening=sorted(initial.items()),
        appointments=scheduled,
        source=strict,
        archived_opening_for_comparison=[
            [x, graph.nodes[x]["opening"]] for x in auxiliary
        ],
        transfers=[nx.shortest_path(tree, a, b) for a, b in transfers]
        + [[DONORS[3], reservoir]],
        probes=DONORS[2:],
        probe_paths=[[nx.shortest_path(tree, x, y) for y in SITES] for x in DONORS[2:]],
        transpositions=[nx.shortest_path(tree, SITES[i], SITES[j]) for i, j in PAIRS],
        upper_triples=TRIPLES,
    )


def native(collider, wiring):
    output = subprocess.check_output(
        ["node", HERE / "relay.mjs", collider], input=json.dumps(wiring).encode()
    )
    readings = json.loads(output)
    five = json.loads((HERE / "five.json").read_text())["collider"]
    assert all(readings[k] == five[k] for k in ("wasm_sha256", "reader_sha256"))
    return readings


def projector(basis):
    return basis * (basis.T * basis).inv() * basis.T


def kernel(matrix):
    directions = matrix.nullspace()
    return sp.Matrix.hstack(*directions) if directions else sp.zeros(matrix.cols, 0)


def seven_basis(raw):
    lowering = sp.Matrix([[int(set(p).issubset(t)) for t in TRIPLES] for p in PAIRS])
    weak = kernel(lowering)
    assert weak.cols == 14
    odd = {}
    for (i, j), permutation in zip(PAIRS, raw["permutations"], strict=True):
        swap = sp.zeros(35)
        for column, t in enumerate(TRIPLES):
            changed = tuple(sorted(j if k == i else i if k == j else k for k in t))
            assert TRIPLES[permutation[column]] == changed
            swap[permutation[column], column] = 1
        assert swap == swap.T and swap**2 == IDENTITY
        odd[i, j] = (IDENTITY - swap) / 2
        assert lowering * swap * weak == sp.zeros(21, 14)
    assert lowering.T * lowering == 15 * IDENTITY - 2 * sum(odd.values(), sp.zeros(35))
    field = sp.diag(*(sp.Rational(e, 36) for e in raw["active_costs"]))
    # Each fully aligned three-site branch raises the electric work by one.
    assert list(field.diagonal()) == [
        sp.Rational(5, 6)
        + sum(len(set(t) & arm) in (0, 3) for arm in [{1, 2, 3}, {4, 5, 6}])
        for t in TRIPLES
    ]
    steady = weak * kernel(lowering * field * weak)
    assert steady.cols == 8 and field * steady == steady * sp.Rational(5, 6)
    flags = {}
    for i, j in product((0, 1), repeat=2):
        test = ((odd[0, 4] - i * IDENTITY) * steady).col_join(
            (odd[5, 6] - j * IDENTITY) * steady
        )
        group = steady * kernel(test)
        assert group.cols == (2 if (i, j) in FLAGS else 0)
        flags[i, j] = group
    return lowering, field, steady, odd, flags


def weighting(odd, flags):
    tag_vectors = sp.Matrix.hstack(*(flags[x] for x in FLAGS))
    rates = sp.symbols("x:3")
    weights = sp.symbols("j:21")
    exchange = sum((g * odd[e] for e, g in zip(PAIRS, weights)), sp.zeros(35))
    residual = exchange * tag_vectors - tag_vectors * sp.diag(
        *(x for x in rates for _ in range(2))
    )
    matrix, _ = sp.linear_eq_to_matrix(list(residual), [*weights, *rates])
    assert matrix.rank() == 18
    # The six independent gains run over these disjoint groups.
    groups = [
        [(1, 2), (1, 3), (2, 3)],
        [(0, 4)],
        [(5, 6)],
        [(0, 5), (0, 6)],
        [(4, 5), (4, 6)],
        [(i, j) for i, j in PAIRS if (i in (1, 2, 3)) != (j in (1, 2, 3))],
    ]
    assert sorted(e for group in groups for e in group) == PAIRS
    a, b, c, d, e, f = sp.symbols("a b c d e f")
    gain = {edge: g for g, group in zip([a, b, c, d, e, f], groups) for edge in group}
    prices = [
        3 * a / 2 + 3 * (d + e) / 2 + 3 * f,
        3 * a / 2 + c + (d + e) / 2 + 4 * f,
        3 * a / 2 + b + c + (d + e) / 2 + 3 * f,
    ]
    substitutions = {weights[i]: gain[edge] for i, edge in enumerate(PAIRS)}
    substitutions.update(dict(zip(rates, prices)))
    assert residual.subs(substitutions) == sp.zeros(35, 6)
    return dict(
        groups_in_order_abcdef=groups,
        energy_in_flag_order=list(map(str, prices)),
        dimension_of_real_setting_space=24 - matrix.rank(),
    )


def stationary(raw, field, steady, odd, flags):
    # Connected example preserving all six columns. It has no 04 or 56 term.
    left = {1, 2, 3}
    setting = [
        edge
        for edge in PAIRS
        if len(set(edge) & left) == 1 or edge in [(0, 5), (0, 6), (4, 5), (4, 6)]
    ]
    assert nx.is_connected(nx.Graph(setting)) and len(setting) == 16
    example = sum((odd[edge] for edge in setting), sp.zeros(35))
    exterior = sp.Rational(raw["common_exterior_squares"], 36)
    instrument = example + field + exterior * IDENTITY
    predictions = [6, 5, 4]
    prices = [x + sp.Rational(5, 6) + exterior for x in predictions]
    tags = [flags[tag] for tag in FLAGS]
    for v, x in zip(tags, prices):
        assert instrument * v == v * x
    # Two contacts give the reversed ordering. Opening all 21 removes the splitting.
    reduced = odd[0, 4] + odd[5, 6]
    common = sum(odd.values(), sp.zeros(35))
    for i, v in enumerate(tags):
        assert reduced * v == i * v
        assert common * v == sp.Rational(15, 2) * v
    release_rejection = IDENTITY - projector(steady)
    assert (release_rejection * instrument * steady).rank() == 2
    assert (release_rejection * reduced * steady).rank() == 2
    assert (release_rejection * common * steady).rank() == 0
    return (
        instrument,
        prices,
        dict(
            active_pairs=setting,
            absolute_c4=list(map(str, prices)),
            exchange_only=predictions,
            two_pair_control=[0, 1, 2],
            all_pairs_control=["15/2"] * 3,
            invariant_pure_weak_directions=6,
        ),
    )


def excitation(raw, odd, flags):
    v = sp.Matrix(raw["source_amplitudes_times_sqrt_eight"])
    assert v == sp.Matrix(
        [
            sp.prod(int(i in t) - int(j in t) for i, j in [(1, 2), (4, 5), (0, 6)])
            for t in TRIPLES
        ]
    )
    assert v.dot(v) == 8

    def exchange(i, j):
        return IDENTITY - 2 * odd[i, j]

    def select(x, tag):
        for edge, parity in zip([(0, 4), (5, 6)], tag):
            x = (odd[edge] if parity else IDENTITY - odd[edge]) * x
        return x

    switched = exchange(0, 3) * v
    launched = [select(v, (0, 0)), select(switched, (0, 1)), select(v, (1, 1))]
    acquisition = []
    for tag, vector in zip(FLAGS, launched):
        pair = flags[tag]
        other = (IDENTITY - odd[1, 2]) * odd[1, 3] * vector
        assert projector(pair) * vector == vector
        assert odd[1, 2] * vector == vector
        assert sp.Matrix.hstack(vector, other).rank() == 2 and vector.dot(other) == 0
        assert projector(pair) * other == other
        assert vector.dot(odd[1, 3] * vector) == vector.dot(vector) / 4
        assert other.dot(other) == 3 * vector.dot(vector) / 16
        acquisition.append(
            dict(
                tag=tag,
                swap_03=tag == (0, 1),
                probability=str(vector.dot(vector) / 8),
                second_direction_conditional="3/16",
            )
        )
    assert [a["probability"] for a in acquisition] == ["3/4", "3/16", "1/4"]
    results = []
    for source in (v, switched):
        outputs = [select(source, t) for t in product([0, 1], repeat=2)]
        results.append([str(x.dot(x) / source.dot(source)) for x in outputs])
        assert sum(outputs, sp.zeros(35, 1)) == source
    # The order comparison alone projects out 56 even for the second echo.
    middle = odd[5, 6] * switched
    assert middle.dot(middle) == 2 and select(middle, (0, 1)) == launched[1]
    assert (
        select(middle, (1, 1)) == launched[2] / 2
        or select(middle, (1, 1)) == -launched[2] / 2
    )
    # Count the lowers on 123 together with one colour singlet.
    count = sp.diag(*(3 - len(set(t) & {1, 2, 3}) for t in TRIPLES))
    one, two = 2 * IDENTITY - count, count - IDENTITY
    core = []
    for tag in FLAGS:
        p = flags[tag]
        neutral = (p.T * p).inv() * p.T * one * p
        charged = (p.T * p).inv() * p.T * two * p
        assert one * two * p == sp.zeros(35, 2)
        assert neutral == neutral[0, 0] * sp.eye(2) and charged == charged[
            0, 0
        ] * sp.eye(2)
        core.append(str(charged[0, 0]))
    assert core == ["1", "1/3", "1"]

    # The 00 and 11 labels have exactly the same reduced records on the left,
    # including the off-diagonal terms. A neutral operation can exchange their tags.
    def split(vector):
        result = sp.zeros(8, 16)
        for t, v0 in zip(TRIPLES, vector):
            i = sum(2**k for k, x in enumerate([1, 2, 3]) if x in t)
            j = sum(2**k for k, x in enumerate([0, 4, 5, 6]) if x in t)
            result[i, j] = v0
        return result

    z, x, w = list(map(split, launched))
    assert z.rank() == w.rank() == 1 and x.rank() == 2
    assert z * z.T / launched[0].dot(launched[0]) == w * w.T / launched[2].dot(
        launched[2]
    )
    swap45 = exchange(4, 5)
    for a, b in [(FLAGS[0], FLAGS[2]), (FLAGS[2], FLAGS[0])]:
        source = projector(flags[a])
        target = projector(flags[b])
        assert source * swap45 * target * swap45 * source == 3 * source / 4
    return (v, middle), dict(
        preparations=acquisition,
        both_flag_orders=["00", "01", "10", "11"],
        original_then_switched=results,
        charged_fraction_of_left_three_plus_one_colour_singlet=core,
        rank_across_left_and_remainder=[z.rank(), x.rank(), w.rank()],
        same_left_density_for_matched_00_and_11=True,
        opposite_tag_probability_after_45="3/4",
    )


def phase_predictions(instrument, price, flags, packets):
    echoes = []
    for x, j in zip(packets, [0, 1]):
        # Forecast the return to the prepared input with the 11 amplitude kept coherent.
        a, b = projector(flags[FLAGS[j]]) * x, projector(flags[(1, 1)]) * x
        assert a + b == x and a.dot(b) == 0 and a.dot(a) == 3 * b.dot(b)
        assert (instrument - price[j] * IDENTITY) * a == sp.zeros(35, 1)
        assert (instrument - price[2] * IDENTITY) * b == sp.zeros(35, 1)
        delta = price[j] - price[2]
        returns = []
        for exposure in [sp.pi / 2, sp.pi]:
            # Evaluate the polynomial giving the propagator on the two-line restriction.
            u = sp.exp(-sp.I * exposure * delta)
            evolved = x + (u - 1) * (instrument - price[2] * IDENTITY) * x / delta
            answer = sp.simplify(abs(x.dot(evolved)) ** 2 / x.dot(x) ** 2)
            assert answer == sp.Rational(5, 8) + sp.Rational(3, 8) * sp.cos(
                delta * exposure
            )
            returns.append(str(answer))
        echoes.append(
            dict(
                tags=[FLAGS[j], FLAGS[2]],
                admitted=str(x.dot(x) / 8),
                gap=str(delta),
                returns_at_pi_over_two_and_pi=returns,
                copied_tag_return="5/8",
            )
        )
    return echoes


def central_probe(raw, instrument, price, flags):
    readings = []
    for probe in raw["probe_readings"]:
        arms = probe.pop("arms")
        swaps = sp.zeros(70)
        for arm in arms:
            assert all(arm[j] == i for i, j in enumerate(arm))
            for i, j in enumerate(arm):
                swaps[j, i] += 1
        assert swaps[:35, :35] == swaps[35:, 35:] == 3 * IDENTITY
        d = sp.Rational(
            probe["neutral_exterior_squares"] - raw["common_exterior_squares"], 36
        )
        assert d == sp.Rational(
            sum(x * x for x in probe["after"]) - sum(x * x for x in probe["before"]), 36
        )
        whole = (
            sp.diag(instrument, instrument + d * IDENTITY)
            + (7 * sp.eye(70) - swaps) / 2
        )
        for tag, e in zip(FLAGS, price):
            u = flags[tag]
            assert swaps[35:, :35] * u == swaps[:35, 35:] * u == -u
            pair = sp.diag(u, u)
            small = sp.Matrix(
                [[e + 2, sp.Rational(1, 2)], [sp.Rational(1, 2), e + 2 + d]]
            )
            assert whole * pair == pair * sp.kronecker_product(small, sp.eye(2))
            centre = small.trace() / 2
            assert 4 * (small - centre * sp.eye(2)) ** 2 == (1 + d * d) * sp.eye(2)
        readings.append(
            dict(
                **probe,
                shift=str(d),
                maximum=str(1 / (1 + d * d)),
                first_peak_in_exchange_actions=str(sp.pi / sp.sqrt(1 + d * d)),
            )
        )
    assert [r["maximum"] for r in readings] == ["144/145", "36/37"]
    return readings


def measure(collider, archive):
    from .relay_spectra import census

    wiring = route(collider, archive)
    raw = native(collider, wiring)
    _, field, steady, odd, flags = seven_basis(raw)
    del raw["permutations"]
    operator, prices, example = stationary(raw, field, steady, odd, flags)
    packets, reading = excitation(raw, odd, flags)
    echoes = phase_predictions(operator, prices, flags, packets)
    probes = central_probe(raw, operator, prices, flags)
    del raw["probe_readings"]
    return dict(
        layout=wiring,
        collider=raw,
        flags=reading,
        connected=example,
        phase_tests=echoes,
        neutral_probes=probes,
        arbitrary_gains_preserving_named_pairs=weighting(odd, flags),
        all_binary_gains=census(steady, odd),
        scope="Fresh preparations at fixed c4 electric gain. Magnetic update parked. Booked actions only.",
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument(
        "--archive", type=Path, help="Path to the release observations folder"
    )
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.dumps(measure(args.collider, args.archive), indent=2) + "\n"
    if args.verify:
        assert result == (HERE / "seven_relay.json").read_text()
        print(
            "Verified the booked triples, reference controls and all binary pair spectra."
        )
    else:
        print(result, end="")
