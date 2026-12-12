"""A booked weak probe reads the three one-vacancy histories and their neutral partners."""

from fractions import Fraction as F
import json
from pathlib import Path
import subprocess

import networkx as nx
import numpy as np
import sympy

HERE = Path(__file__).resolve().parent


def contacts(graph, chain, collider, wasm, attachment, energy):
    centre = chain[2]
    distances = nx.single_source_shortest_path_length(graph, centre)
    candidates = sorted(
        (d, x) for x, d in distances.items() if graph.nodes[x]["record"][8][5] == 1
    )
    references = [x for d, x in candidates[:9]]
    tree = nx.bfs_tree(graph, centre, sort_neighbors=sorted)
    probe = min(set(tree.successors(chain[attachment])) - set(chain))
    sites = {
        x
        for v in [*chain, *references, probe]
        for x in nx.shortest_path(tree, centre, v)
    }
    links = sorted(tree.subgraph(sites).edges)
    assert all(
        tree.has_edge(a, b) or tree.has_edge(b, a) for a, b in zip(chain, chain[1:])
    )
    assert references == energy["references"] and energy["path"] == chain
    loops = energy["return_paths_for_shift"]
    for path in loops:
        assert all(graph.has_edge(a, b) for a, b in zip(path, path[1:]))
    halo = sorted({y for x in chain for y in graph[x]} - set(chain))
    assert halo == energy["halo"]
    setup = dict(
        sites=sorted(sites),
        tree=links,
        chain=chain,
        halo=halo,
        references=references,
        probe=probe,
        attachment=attachment,
        loops=loops,
    )
    raw = subprocess.check_output(
        ["node", HERE / "probe.mjs", collider], input=json.dumps(setup).encode()
    )
    native = json.loads(raw)
    assert native["wasm"] == wasm
    basis = {tuple(row["word"]): i for i, row in enumerate(native["columns"])}
    assert len(basis) == 20
    swaps = np.zeros((5, 20, 20), dtype=int)
    for i, row in enumerate(native["columns"]):
        for j, out in enumerate(row["outputs"]):
            direct = row["word"].copy()
            direct[j], direct[-1] = direct[-1], direct[j]
            assert direct == out
            swaps[j, basis[tuple(out)], i] = 1
    flux = np.asarray([row["twicePathFlux"] for row in native["columns"]])
    return setup, basis, swaps, flux


def flags(basis, charged, neutral):
    """Columns v arise from the native source. The outer odd/even outcomes select u."""

    def embed(vector, probe):
        column = np.zeros(20, dtype=int)
        for word, value in vector.items():
            column[basis[(*word, probe)]] = value
        return column

    def project(vector, a, b, sign):
        result = vector.copy()
        for word, i in basis.items():
            swapped = list(word)
            swapped[a], swapped[b] = swapped[b], swapped[a]
            result[basis[tuple(swapped)]] += sign * vector[i]
        return result

    def label(columns, probe):
        left, middle, right = [embed(v, probe) for v in columns]
        # Keep a common integer numerator for each unnormalized ray.
        selected = np.column_stack([2 * left + middle, middle, 2 * right + middle])
        assert np.array_equal(project(left, 0, 1, 1), selected[:, 0])
        assert np.array_equal(project(right, 3, 4, 1), selected[:, 2])
        assert np.array_equal(selected.T @ selected, np.diag([12, 4, 12]))
        for col, (odd_left, odd_right) in enumerate(
            [(False, True), (True, True), (True, False)]
        ):
            vector = selected[:, col]
            for a, b, odd in [(0, 1, odd_left), (3, 4, odd_right)]:
                assert np.array_equal(
                    project(vector, a, b, -1), (2 if odd else 0) * vector
                )
        return selected

    return label(charged, 4), label(neutral, 5)


def matrix_rows(amplitudes, inputs, outputs):
    norm_in = np.sum(inputs**2, axis=0)
    norm_out = np.sum(outputs**2, axis=0)
    return [
        [
            str(F(int(x) ** 2, int(25 * norm_in[i] * norm_out[j])))
            for j, x in enumerate(row)
        ]
        for i, row in enumerate((outputs.T @ amplitudes).T)
    ]


def neutral_test(energy, setup, basis, flux, partner):
    # Keep the same four path circulations as the charged release. At a full
    # turn per electric unit, half-integer differences give relative signs.
    table = energy["collider"]["balanced"]
    selected = []
    for pair, expected in zip(
        table["upper_pairs"], table["twice_path_flux"], strict=True
    ):
        word = tuple(4 if str(j) in pair else 5 for j in range(5)) + (4,)
        i = basis[word]
        assert list(flux[i]) == expected
        opposite = basis[tuple(9 - x for x in word)]
        neighbours = np.arange(4)
        total = 6 * (
            neighbours + 1 - [1, 1, 3, 3] - (neighbours >= setup["attachment"])
        )
        assert np.array_equal(flux[i] + flux[opposite], total)
        selected.append(opposite)
    work = np.sum(flux[selected] ** 2, axis=1)
    assert np.all((work - 36) % 72 == 0)
    signs = (-1) ** ((work - 36) // 72)
    inputs = partner[selected, :]
    after = signs[:, None] * inputs
    matrix = matrix_rows(5 * after, inputs, inputs)
    spill = [str(1 - sum(map(F, row))) for row in matrix]
    # A weak lowering/raising comparison sees departures from the doublet.
    incidence = sympy.Matrix(
        [[int(str(j) in pair) for pair in table["upper_pairs"]] for j in range(5)]
    )
    assert incidence * sympy.Matrix(inputs) == sympy.zeros(5, 3)
    leakage = incidence * sympy.diag(*map(int, work)) * sympy.Matrix(inputs)
    return dict(
        probe=setup["probe"],
        attachment=setup["attachment"],
        neutral_path_work=[str(F(int(e), 144)) for e in work],
        rank_outside_doublet=leakage.rank(),
        after_one_turn=matrix,
        other_outcomes=spill,
    )


def compare(graph, chain, collider, wasm, charged, neutral):
    energy = json.loads((HERE.parent / "independent_energy/five.json").read_bytes())
    setup, basis, swaps, flux = contacts(graph, chain, collider, wasm, 2, energy)
    start, partner = flags(basis, charged, neutral)
    tests = [neutral_test(energy, setup, basis, flux, partner)]
    for attach in [0, 4]:
        changed, words, actions, other_flux = contacts(
            graph, chain, collider, wasm, attach, energy
        )
        assert words == basis and np.array_equal(actions, swaps)
        tests.append(neutral_test(energy, changed, words, other_flux, partner))
    assert tests[0]["after_one_turn"] == [
        ["1/9", "0", "0"],
        ["0", "1", "0"],
        ["0", "0", "1/9"],
    ]
    assert tests[1]["after_one_turn"][1] == ["1/3", "0", "0"]
    assert tests[2]["after_one_turn"][1] == ["0", "0", "1/3"]
    # With a neutral probe, a flip exchanges one lower on the chain for the probe upper.
    # Build the collective reading directly in the measured charge/flux basis.
    summed = swaps.sum(axis=0)
    assert np.array_equal(summed @ start, 2 * start + partner)
    assert np.array_equal(summed @ partner, 2 * partner + start)
    # Each control arm has amplitude 1/sqrt(5) at input and the same at the bright output.
    bright = matrix_rows(summed @ start, start, partner)
    assert bright == [["1/25" if i == j else "0" for j in range(3)] for i in range(3)]
    # The middle contact alone distinguishes the middle preparation from the ends.
    middle = matrix_rows(5 * swaps[2] @ start, start, partner)
    # Clear the factor 1/2 from the sum of all odd projectors.
    twice_generator = 5 * np.eye(20, dtype=int) - summed
    assert np.array_equal(twice_generator @ (start + partner), 2 * (start + partner))
    assert np.array_equal(twice_generator @ (start - partner), 4 * (start - partner))
    # Independent finite path approximation of the simultaneous pulse. The measurement
    # interval is the booked odd-projector action, with all other generators parked.
    probe_lower = np.array([w[-1] == 5 for w in basis])

    def compiled(steps):
        vector = start.astype(complex)
        fraction = np.expm1(-1j * np.pi / (2 * steps)) / 2
        for _ in range(steps):
            for swap in [*swaps, *swaps[::-1]]:
                vector += fraction * (vector - swap @ vector)
        weights = np.sum(abs(vector) ** 2, axis=0)
        assert np.max(abs(weights - [12, 4, 12])) < 1.0e-9
        captured = abs(partner.T @ vector) ** 2 / (
            np.sum(partner**2, axis=0)[:, None] * weights
        )
        return dict(
            symmetric_steps=steps,
            caught_same_tag=np.diag(captured).round(10).tolist(),
            probe_lower=(np.sum(abs(vector[probe_lower]) ** 2, axis=0) / weights)
            .round(10)
            .tolist(),
        )

    # All five current doublets on the ten lower words obey the same probe rule.
    # The three tagged inputs span precisely the space reached from this vacant path.
    sub = summed[probe_lower][:, ~probe_lower]
    assert np.array_equal(sub.T @ sub @ start[~probe_lower], start[~probe_lower])
    levels = sympy.Matrix(sub.T @ sub).eigenvals()
    assert levels == {1: 5, 4: 4, 9: 1}
    raw_columns = np.zeros_like(start)
    for j, v in enumerate(charged):
        for word, sign in v.items():
            raw_columns[basis[(*word, 4)], j] = sign
    selectors = matrix_rows(5 * raw_columns, raw_columns, start)
    assert selectors == [["3/4", "1/4", "0"], ["0", "1", "0"], ["0", "1/4", "3/4"]]
    assert np.array_equal((summed @ start)[probe_lower], partner[probe_lower])
    assert np.array_equal(
        sum(s.T @ np.diag(probe_lower.astype(int)) @ s for s in swaps) @ start,
        3 * start,
    )
    return dict(
        **setup,
        arms_length=[2 * abs(j - 2) + 1 for j in range(5)],
        sharp_joint_words=len(basis),
        ldc_endpoint_transpositions=15 * len(basis),
        channels=["u0", "u2", "u4"],
        outer_odd_flags=[[0, 1], [1, 1], [1, 0]],
        source_selector_probabilities=selectors,
        handed_to_neutral_in_bright_port=bright,
        any_probe_lower="3/5",
        same_input_in_bright_port="4/25",
        other_ports="4/5",
        central_contact_only=middle,
        squared_collective_raising_multiplicities={
            str(k): int(levels[k]) for k in sorted(levels)
        },
        simultaneous_probe_generator_on_each_charged_neutral_pair=[
            ["3/2", "-1/2"],
            ["-1/2", "3/2"],
        ],
        simultaneous_transfer_at_pi=[1, 1, 1],
        compiled_pi_comparison=[compiled(n) for n in (4, 16, 64)],
        neutral_electric_comparison=tests,
    )
