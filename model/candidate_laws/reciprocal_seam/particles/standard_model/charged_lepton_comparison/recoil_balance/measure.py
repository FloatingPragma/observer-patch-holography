"""What can an impulse on the entire eleven-stock packet weigh on a Level 202 track?"""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path
import subprocess

import networkx as nx
import numpy as np
import sympy as sp
from scipy.optimize import linear_sum_assignment

from ..... import electric
from ..independent_energy.five import PATH, PAIRS, doublets
from ..weak_reactions.cascade import CAMERA, RUNS, local_rows, records

HERE = Path(__file__).resolve().parent
# A centred seven-placement guide, with three consecutive members on every arm.
# Indices on the spine increase from left to right. The return list starts at the left.
TRACK = [
    1569393276,
    1569393265,
    1569393267,
    1569393264,
    1569393220,
    1569393544,
    1569393547,
    1569393545,
    1569393550,
    1569393538,
    1569393217,
]
ARMS = [
    [1569393242, 1569393245, 1569393237],
    [1569393266, 1569393278, 1569393273],
    [1569393240, 1569393243, 1569393241],
    [1569393223, 1569393221, 1569393229],
    [1569393592, 1569393572, 1569393575],
    [1569393546, 1569393593, 1569393595],
    [1569393222, 1569393228, 1569393231],
    [1569393551, 1569393548, 1569393537],
    [1569393539, 1569393536, 1569392768],
]
BACK = [
    1569393276,
    1569393279,
    1569393277,
    1569393274,
    1569393275,
    1569393272,
    1569393224,
    1569393227,
    1569393225,
    1569393230,
    1569393218,
    1569393219,
    1569393217,
]
KICKS = tuple(range(-3, 4))
COLOURS = sorted(permutations((1, 2, 3)))
INTERNAL = [(0, 1), (0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4)]
Q = electric.CHARGE_THIRDS


def sha(data):
    return sha256(data).hexdigest()


def window(n):
    return TRACK[n : n + 5]


def packet(n):
    return [*window(n), *ARMS[n], *ARMS[n + 2]]


def spectators(graph):
    # Three archived colours on the outside return path, each with no direct link to the guide.
    return [(x, graph.nodes[x]["opening"]) for x in (BACK[3], BACK[5], BACK[8])]


def links(graph):
    return sorted(tuple(sorted(pair)) for pair in graph.edges)


def fixture(collider, archive):
    raw = (collider / CAMERA).read_bytes()
    assert (
        sha(raw) == "c0860409023144b2658b6594d4cee3328e08152ef3b2e1e2a25bf0213066e9be"
    )
    camera = json.loads(raw)["nodes"]
    if archive:
        local_rows(archive, camera)
    survey, _, _, _ = records(camera)
    five_raw = (HERE.parent / "independent_energy/five.json").read_bytes()
    five = json.loads(five_raw)
    assert five["manifest_sha256"] == RUNS[five["run"]]
    assert [survey.nodes[v]["opening"] for v in PATH] == [0, 6, 0, 6, 0]
    assert PATH == window(3) == five["path"]
    tree = nx.Graph()
    nx.add_path(tree, TRACK)
    for i, arm in enumerate(ARMS):
        nx.add_path(tree, [TRACK[1 + i], *arm])
    assert nx.is_tree(tree) and len(tree) == 38
    local = survey.subgraph(tree)
    fixed = spectators(survey)
    assert sorted(x for _, x in fixed) == [1, 2, 3]
    assert not any(survey.has_edge(x, v) for x, _ in fixed for v in tree)
    assert set(tree) & set(BACK) == {TRACK[0], TRACK[-1]}
    assert BACK[0] == TRACK[0] and BACK[-1] == TRACK[-1]
    region = survey.subgraph(set(tree) | set(BACK))
    assert all(region.has_edge(x, y) for x, y in tree.edges)
    assert all(region.has_edge(x, y) for x, y in zip(BACK, BACK[1:]))
    assert all(
        len(region.subgraph(packet(n))) == 11
        and nx.is_connected(region.subgraph(packet(n)))
        for n in range(7)
    )
    rows = {x[0]: x for x in camera}
    receipts = []
    for x, y in links(region):
        a, b = rows[x], rows[y]
        i = a[4].index(y)
        j = a[5][i]
        assert b[4][j] == x and b[5][j] == i and a[7][i] == b[7][j] > 0
        assert a[8][i] == -b[8][j]
        receipts.append([x, y, a[3][i], b[3][j], a[7][i], a[8][i]])
    schedule = five["schedule"]
    assert {tuple(sorted([row["a"], row["b"]])) for row in schedule} == {
        tuple(sorted([a, b])) for a in PATH for b in survey[a]
    }
    for row in schedule:
        assert survey[row["a"]][row["b"]]["rank"] == row["rank"]
    data = dict(
        track=TRACK,
        arms=ARMS,
        back=BACK,
        spectators=fixed,
        edges=links(region),
        schedule=schedule,
    )
    result = json.loads(
        subprocess.check_output(
            ["node", HERE / "carry.mjs", collider], input=json.dumps(data).encode()
        )
    )
    assert result["wasm"] == five["collider"]["wasm_sha256"]
    assert result["reader"] == five["collider"]["reader_sha256"]
    assert result["launch"] == five["collider"]["balanced"]["launches"]
    assert result["twice_path_flux"] == five["collider"]["balanced"]["twice_path_flux"]
    for i, j, change in result["sharp_swaps"]:
        x = electric.swap_term(i, j)
        assert [x.left, x.right, x.flux, x.amplitude] == [j, i, change, 1]
    del result["sharp_swaps"]
    addresses = dict(
        camera_sha256=sha(raw),
        camera_rows=len(camera),
        five_sha256=sha(five_raw),
        track=TRACK,
        arms=ARMS,
        back=BACK,
        fixed_colour_stocks=fixed,
        centres=[window(n)[2] for n in range(7)],
        service_columns=[
            "owner_a",
            "owner_b",
            "port_a",
            "port_b",
            "rank",
            "archived_a_flux_change_thirds",
        ],
        enrolled=receipts,
    )
    return tree, local, region, survey, camera, addresses, result


def distance_certificate(tree, survey, camera):
    """A swap crosses at most one unit of load when no double is present."""
    fringe = {
        row[0] for row in camera if any(y is None and r for y, r in zip(row[4], row[7]))
    }
    to_fringe = nx.multi_source_dijkstra_path_length(survey, fringe, weight=None)
    nearest = min(to_fringe[x] for x in tree)

    # Check every minimum with primal and dual integer certificates.
    def matrix(graph):
        dist = {v: nx.single_source_shortest_path_length(graph, v) for v in tree}
        costs = np.zeros((7, 7), dtype=int)
        for a, b in combinations(range(7), 2):
            table = np.array([[dist[x][y] for y in packet(b)] for x in packet(a)])
            rows, cols = linear_sum_assignment(table)
            value = int(table[rows, cols].sum())
            # Integral bipartite assignment dual potentials from the matched edges.
            rent = np.zeros(11, dtype=int)
            reduced = table[rows] - table[rows, cols, None]
            for _ in range(11):
                rent = np.minimum(rent, (rent[cols, None] + reduced).min(axis=0))
            pays = table[rows, cols] - rent[cols]
            assert np.all(pays[:, None] + rent <= table[rows])
            assert int(pays.sum() + rent.sum()) == value
            costs[a, b] = costs[b, a] = value
        return costs, max(dist[x][y] for x in tree for y in tree)

    costs, diameter = matrix(survey)
    restricted, _ = matrix(tree)
    assert 2 * (nearest + 1) > diameter
    assert costs[costs > 0].min() == 17 and restricted[restricted > 0].min() == 34
    return dict(
        full_camera=costs.tolist(),
        tree_only=restricted.tolist(),
        max_camera_distance_between_guide_sites=diameter,
        minimum_steps_from_guide_to_unseen_owner=nearest + 1,
        minimum_transfers=17,
        translation_independent_moments_through=16,
    )


def station_columns(region, survey, n, births):
    """Construct the complete sharp electric word independently by tree accumulation."""
    data = nx.Graph()
    nx.add_path(data, TRACK)
    nx.add_path(data, BACK[1:])
    for j, arm in enumerate(ARMS):
        nx.add_path(data, [TRACK[j + 1], *arm])
    assert nx.is_tree(data) and set(region) == set(data)
    root = BACK[0]
    toward_root = list(reversed(list(nx.bfs_edges(data, root))))
    index = {v: i for i, v in enumerate(sorted(region))}
    edges = links(region)
    edge_id = {p: j for j, p in enumerate(edges)}
    circulation = [0] * len(edges)
    # At the closing edge BACK[1] -> BACK[0], add +3 half-thirds.
    for a, b in zip([*TRACK, *BACK[-2:0:-1]], [*TRACK[1:], *BACK[-2::-1]]):
        circulation[edge_id[min(a, b), max(a, b)]] = 3 if a < b else -3
    assert sum(abs(f) for f in circulation) == 3 * (len(TRACK) + len(BACK) - 2)
    terms = []
    for pair_index, pair in enumerate(PAIRS):
        values = {v: (4 if j in pair else 5) for j, v in enumerate(window(n))}
        for arm in [ARMS[n], ARMS[n + 2]]:
            values.update(zip(arm, (1, 2, 3)))
        values.update(spectators(survey))
        assert sum(Q[values[v]] for v in packet(n)) == -3
        charge = {x: Q[values.get(x, 0)] for x in region}
        flux = circulation.copy()
        for b, a in toward_root:
            flux[edge_id[min(a, b), max(a, b)]] += 2 * charge[a] * (1 if a < b else -1)
            charge[b] += charge[a]
        assert charge[root] == 0
        assert sum(f * f for f in flux) == births["work_times_144"][pair_index][n]
        gap = births["twice_path_flux"][pair_index]
        assert gap == [
            flux[edge_id[min(a, b), max(a, b)]] * (1 if a < b else -1)
            for a, b in zip(window(n), window(n)[1:])
        ]
        assert Q[1] == Q[2] == Q[3]
        words = {}
        for a, b in product(COLOURS, repeat=2):
            values.update(zip(ARMS[n], a))
            values.update(zip(ARMS[n + 2], b))
            stocks = tuple(values.get(x, 0) for x in sorted(region))
            sign = (-1) ** sum(
                p[i] > p[j] for p in (a, b) for i, j in combinations(range(3), 2)
            )
            words[stocks, tuple(flux)] = sign
        assert len(words) == 36
        terms.append(words)
    return index, edge_id, terms


def numbered_modes(native):
    rays = sp.Matrix(
        [r["conditional_amplitudes_times_two"] for r in native["launch"]]
    ).T
    left, middle, right = rays.columnspace()
    modes = sp.Matrix.hstack(2 * left + middle, middle, 2 * right + middle)
    _, _, expected = doublets()
    assert modes == 2 * expected
    assert modes.T * modes == sp.diag(12, 4, 12)
    return modes


def decimal(x):
    return round(float(x), 11) or 0.0


def local_action(local, region, survey, native, modes):
    """Apply H once without projecting to fixed positions or dropping colour permutations."""
    observations = []
    total_weights = []
    d = []
    seen = set()
    for n in range(7):
        index, fields, charges = station_columns(region, survey, n, native)
        positions = set()
        occupied = set(packet(n))
        mask = sum(1 << index[x] for x in occupied)
        count = len(list(nx.edge_boundary(local, occupied)))
        d.append(count)
        channels = []
        for mode in range(3):
            amp = {
                word: int(modes[j, mode]) * sign
                for j, states in enumerate(charges)
                if modes[j, mode]
                for word, sign in states.items()
            }
            norm = sum(x * x for x in amp.values())
            assert norm in (12 * 36, 4 * 36)
            off = defaultdict(int)
            escaped = set()
            for (stocks, flux), coefficient in amp.items():
                assert max(map(abs, flux)) <= 6
                assert sum(u * u for u in flux) == 270
                for left, right in links(local):
                    i, j = index[left], index[right]
                    a, b = stocks[i], stocks[j]
                    if a == b:
                        continue
                    edge = fields[left, right]
                    term = electric.swap_term(a, b, F(flux[edge], 2))
                    assert term.amplitude == 1 and term.left == b and term.right == a
                    moved = list(stocks)
                    moved[i], moved[j] = term.left, term.right
                    shifted = list(flux)
                    shifted[edge] = int(2 * term.flux)
                    key = tuple(moved), tuple(shifted)
                    # The numerator of the odd-projector sum in halves.
                    off[stocks, flux] += coefficient
                    off[key] -= coefficient
                    if (a == 0) != (b == 0):
                        escaped.add(key)
            assert not (escaped & set(amp))
            lost = F(sum(off[k] ** 2 for k in escaped), 4 * norm)
            assert lost == F(count, 4)
            exchange = F(sum(v * off[k] for k, v in amp.items()), 2 * norm)
            variance = F(sum(v * v for v in off.values()), 4 * norm) - exchange**2
            assert variance >= lost > 0
            mean = F(270, 144) + 8 * count + exchange
            channels.append(
                dict(
                    odd_mean=str(exchange),
                    total_mean=str(mean),
                    variance=str(variance),
                    escaped_norm_sq=str(lost),
                )
            )
            assert all(
                (
                    sum((1 << index[x]) for x in local if k[0][index[x]]) ^ mask
                ).bit_count()
                == 2
                for k in escaped
            )
            # Repeated sharp words within one placement can interfere, across placements cannot.
            positions.update(off)
        assert positions.isdisjoint(seen)
        seen.update(positions)
        observations.append(dict(placement=n, occupied_vacant=count, channels=channels))
    for j in range(3):
        mean = sum(F(row["channels"][j]["total_mean"]) for row in observations) / 7
        second = (
            sum(
                F(row["channels"][j]["variance"])
                + F(row["channels"][j]["total_mean"]) ** 2
                for row in observations
            )
            / 7
        )
        total_weights.append(
            dict(phase_independent_work=str(mean), variance=str(second - mean**2))
        )
    # At the chosen exposure every first-order escaped word has a unique source.
    # The diagonal changes by at most 32 contact units plus 3/4 from the field.
    # Unitary Duhamel remainder for the off-diagonal swap terms.
    exposure = F(1, 512)
    bound = F(len(local.edges), 2)
    assert bound == F(43, 2)
    tail = (bound * exposure) ** 2 / 2

    def escape(coefficient):
        # The rational lower approximation to the leading amplitude is rounded down.
        from math import isqrt

        lead = F(
            isqrt(coefficient.numerator * 10**16 // coefficient.denominator), 10**8
        )
        assert lead**2 <= coefficient
        lower = exposure * (1 - 33 * exposure / 2) * lead - tail
        assert lower > 0
        return str(lower**2)

    loss = F(sum(d), 28)
    return dict(
        contact_count=len(local.edges),
        placements=observations,
        equal_modulus=total_weights,
        leakage_coefficient=str(loss),
        exposure=str(exposure),
        dyson_tail_norm_at_most=str(tail),
        lost_probability_lower_equal_modulus=escape(loss),
        lost_probability_lower_any_placement=escape(F(min(d), 4)),
    )


def internal(native, modes):
    rates = {
        tuple(pair): sp.eye(10)[:, indices]
        for pair, indices in zip(
            PAIRS, native["internal_dressed_permutations"], strict=True
        )
    }
    odd = {p: (sp.eye(10) - s) / 2 for p, s in rates.items()}
    for p, s in rates.items():
        assert s.T == s and s * s == sp.eye(10)
        for i, pair in enumerate(PAIRS):
            moved = tuple(sorted({p[0]: p[1], p[1]: p[0]}.get(y, y) for y in pair))
            assert s[PAIRS.index(moved), i] == 1
    assert odd[0, 1] * modes == modes * sp.diag(0, 1, 1)
    assert odd[3, 4] * modes == modes * sp.diag(1, 1, 0)
    lines = []
    for n in range(7):
        electric_work = sp.diag(
            *(sp.Rational(row[n], 144) for row in native["work_times_144"])
        )
        h = electric_work + sum((odd[p] for p in INTERNAL), sp.zeros(10))
        measured = (modes.T * modes).inv() * modes.T * h * modes
        assert measured == sp.diag(27, 35, 43) / 8
        assert h * modes == modes * measured
        lines.append(measured)
    assert all(x == lines[0] for x in lines)
    return dict(
        tags=["u0", "u2", "u4"],
        odd_flags=[[0, 1], [1, 1], [1, 0]],
        pairs=INTERNAL,
        balanced_exterior=str(F(270 - 36, 144)),
        total_lines=list(map(str, lines[0].diagonal())),
    )


def boost_and_field(modes):
    """Position from load is independent of the two upper locations. Charge need not be."""
    spine_index = {s: j for j, s in enumerate(TRACK)}
    for j, arm in enumerate(ARMS):
        spine_index.update({x: j + 1 for x in arm})
    shifts = []
    for n in range(7):
        assert F(sum(spine_index[x] for x in packet(n)), 11) == n + 2
        current = [
            sum(spine_index[x] for i, x in enumerate(window(n)) if i not in pair)
            - F(sum(spine_index[x] for x in packet(n)[5:]), 3)
            for pair in PAIRS
        ]
        shifts.append([int(d - n) for d in current])
    assert all(row == shifts[0] for row in shifts)
    # Equality of a local diagonal phase on all terms of each tagged packet
    # forces equal phases across the track when each arm shares its spine phase.
    required = nx.Graph()
    required.add_nodes_from(TRACK)
    for n, j in product(range(7), range(3)):
        active = [set(pair) for i, pair in enumerate(PAIRS) if modes[i, j]]
        for x, y in combinations(active, 2):
            if len(x ^ y) == 2:
                a, b = sorted(x ^ y)
                required.add_edge(window(n)[a], window(n)[b])
    assert nx.is_connected(required)
    phase = np.array(modes.tolist(), float)
    phase /= np.linalg.norm(phase, axis=0)
    panels = []
    for m in range(4):
        q = m * 2 * np.pi / 7
        tilted = np.exp(1j * q * np.array(shifts[0]))[:, None] * phase
        conditional = np.abs(phase.T @ tilted) ** 2
        missing = 1 - conditional.sum(axis=0)
        if m:
            assert min(missing) > 0
        panels.append(
            dict(
                magnitude=m,
                from_tag_to_tag=conditional.T.round(12).tolist(),
                outside_tags=np.maximum(missing, 0).round(12).tolist(),
            )
        )
    return dict(
        load_centre_minus_n=2,
        negative_charge_centre_minus_n=shifts[0],
        fixed_tag_phase_contacts=links(required),
        charge_impulse=panels,
    )


def neutral_timer(region, survey):
    neighbours = sorted({x for u in region for x in survey[u] if x not in region})
    pair = min(
        (x, y)
        for x in neighbours
        for y in survey[x]
        if y not in region and [survey.nodes[v]["opening"] for v in [x, y]] == [4, 0]
    )
    x, y = pair
    assert survey[x][y]["rank"] == 21
    assert survey.nodes[x]["q"] == survey.nodes[y]["q"] == 0
    label = electric.swap_term(4, 0)
    assert (label.left, label.right, label.amplitude, label.flux) == (0, 4, 1, 0)
    odd = (np.eye(2) - np.array([[0, 1], [1, 0]])) / 2
    output = []
    for t in [0, 1 / 512, 1]:
        v = (np.eye(2) + np.expm1(-1j * t) * odd)[:, 0]
        received = abs(v[1]) ** 2
        quarter = abs(v[0] - 1j * v[1]) ** 2 / 2
        assert abs(np.arctan2(2 * quarter - 1, 1 - 2 * received) - t) < 1.0e-12
        output.append(
            dict(exposure=t, transfer=decimal(received), quarter=decimal(quarter))
        )
    return dict(pair=pair, rank=survey[x][y]["rank"], first_turn=output)


def collective(native, modes):
    """Full seven by ten sharp sector with dressed closing move and internal terms."""
    # On T the response is in the position coordinate. A two-arm flag of (I-T)/2
    # returns probability (1-cos q)/2. The quarter-phase setting resolves both signs.
    t = np.roll(np.eye(7), 1, axis=0)
    assert np.array_equal(np.linalg.matrix_power(t, 7), np.eye(7))
    copied = np.eye(7) / 7
    for arm in [-1, 1j]:
        port = (np.eye(7) + arm * t) / 2
        assert abs(np.trace(port @ copied @ port.conj().T) - 0.5) < 1.0e-12
    internal_h = np.diag([row[0] / 144 for row in native["work_times_144"]])
    for p, permutation in zip(
        PAIRS, native["internal_dressed_permutations"], strict=True
    ):
        if p in INTERNAL:
            internal_h += (np.eye(10) - np.eye(10)[:, permutation]) / 2
    tagged = np.array(modes.tolist(), float)
    tagged /= np.linalg.norm(tagged, axis=0)
    pointer = np.array([27, 35, 43]) / 8
    full = np.kron(np.eye(7), internal_h) + np.kron(
        np.eye(7) - (t + t.T) / 2, np.eye(10)
    )
    turn = np.kron(t, np.eye(10))
    assert np.max(abs(full @ turn - turn @ full)) < 1.0e-14
    spectrum, vectors = np.linalg.eigh(full)
    after = (vectors * np.exp(-1j * spectrum)) @ vectors.T
    halved = full - 0.5 * (np.eye(70) - (turn + turn.T) / 2)
    frequencies, axes = np.linalg.eigh(halved)
    control = (axes * np.exp(-1j * frequencies)) @ axes.T
    base = np.kron(np.ones((7, 1)) / np.sqrt(7), tagged)
    hits = []
    measured = {}
    for m in KICKS:
        q = 2 * np.pi * m / 7
        packet_fourier = np.exp(1j * q * np.arange(7)) / np.sqrt(7)
        state = np.kron(packet_fourier[:, None], tagged)
        directed = np.diag(state.conj().T @ turn @ state)
        assert np.max(abs(directed - np.exp(-1j * q))) < 1.0e-12
        odd = np.sum(abs((state - turn @ state) / 2) ** 2, axis=0)
        signed = np.sum(abs((state + 1j * turn @ state) / 2) ** 2, axis=0)
        gains = np.real(np.diag(state.conj().T @ full @ state)) - pointer
        assert np.max(abs(gains - 2 * odd)) < 1.0e-12
        assert np.max(abs(full @ state - state * (pointer + gains))) < 1.0e-12
        assert np.max(abs(2 * signed - 1 - np.sin(q))) < 1.0e-12
        if m:
            incident = (base + state) / np.sqrt(2)
            dark = (base - state) / np.sqrt(2)
            read = abs(dark.conj().T @ after @ incident) ** 2
            assert np.max(abs(read - np.diag(np.sin(gains / 2) ** 2))) < 1.0e-12
            half_read = abs(dark.conj().T @ control @ incident) ** 2
            assert np.max(abs(half_read - np.diag(np.sin(gains / 4) ** 2))) < 1.0e-12
        measured[m] = float(gains[0])
        hits.append(
            dict(
                m=m,
                kinetic=decimal(gains[0]),
                odd=decimal(odd[0]),
                quarter=decimal(signed[0]),
                dark_at_one=decimal(read[0, 0]) if m else None,
                half_hopping_dark_at_one=decimal(half_read[0, 0]) if m else None,
            )
        )
    speed_sq = measured[1] ** 2 + measured[1] * (
        measured[2] ** 2 - 4 * measured[1] ** 2
    ) / (4 * measured[1] - measured[2])
    rest = (measured[2] ** 2 - 4 * measured[1] ** 2) / (
        2 * (4 * measured[1] - measured[2])
    )
    a = 2 * np.cos(2 * np.pi / 7)
    assert 31 / 25 < a < 5 / 4 and abs(a**3 + a**2 - 2 * a - 1) < 1.0e-12
    assert (
        abs(rest - a * a / 4 - a) < 1.0e-12 and abs(speed_sq - a / 2 - 3 / 4) < 1.0e-12
    )
    error = measured[3] ** 2 + 2 * rest * measured[3] - 9 * speed_sq
    assert abs(error - 7 * (a * a - 3) / 4) < 1.0e-12
    predicted = np.sqrt(rest**2 + 9 * speed_sq) - rest

    def residual(k):
        return k[2] - (a * a + a) * k[1] + (a * a + 2 * a) * k[0]

    kernels = 1 - np.cos(2 * np.pi / 7 * np.outer(np.arange(1, 4), np.arange(1, 4)))
    assert all(abs(residual(row)) < 1.0e-12 for row in kernels[:2])
    assert residual(kernels[2]) > 7
    controls = []
    for initial in pointer:
        target = np.sqrt(initial**2 + np.arange(1, 4) ** 2) - initial
        coefficients = np.linalg.solve(kernels, target)
        changed = sum(
            c
            * (
                np.eye(7)
                - (np.linalg.matrix_power(t, d) + np.linalg.matrix_power(t.T, d)) / 2
            )
            for d, c in enumerate(coefficients, 1)
        )
        opposite = np.linalg.eigvalsh(changed)
        assert np.max(abs(opposite - np.array([0, *np.repeat(target, 2)]))) < 1.0e-12
        assert residual(target) > 0
        controls.append(
            dict(
                supplied_rest=decimal(initial),
                first_momentum_times_speed=1,
                gains=coefficients.round(12).tolist(),
                kinetic=target.round(12).tolist(),
                residual=decimal(residual(target)),
            )
        )
    return dict(
        signed_readings=hits,
        common_rest_two_bin_fit=decimal(rest),
        first_momentum_times_speed_squared=decimal(speed_sq),
        predicted_third=decimal(predicted),
        predicted_dark_at_one=decimal(np.sin(predicted / 2) ** 2),
        third_squared_shell_error=decimal(error),
        copied_position=dict(odd="1/2", quarter="1/2"),
        range_residuals=list(map(decimal, map(residual, kernels))),
        three_range_signed_gain_controls=controls,
    )


def main(args):
    tree, local, region, survey, camera, addresses, native = fixture(
        args.collider, args.archive
    )
    distances = distance_certificate(tree, survey, camera)
    modes = numbered_modes(native)
    return dict(
        release="20261203-electric-seams-v1",
        manifests=RUNS,
        geometry=addresses,
        collider=native,
        distances=distances,
        code=[[int(v) for v in row] for row in modes.tolist()],
        internal=internal(native, modes),
        local=local_action(local, region, survey, native, modes),
        timer=neutral_timer(region, survey),
        impulse=boost_and_field(modes),
        collective=collective(native, modes),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument(
        "--archive",
        type=Path,
        help="Directory containing both Level 202 release observations",
    )
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.dumps(main(args), indent=2) + "\n"
    if args.verify:
        assert result == (HERE / "readings.json").read_text()
        print("Whole-packet sharp transfer, local release and held impulse verified.")
    else:
        print(result, end="")
