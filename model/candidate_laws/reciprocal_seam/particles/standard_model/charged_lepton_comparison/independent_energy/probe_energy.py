"""Independent work and order checks on the three five-site charge-probe positions."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess

import networkx as nx
import numpy as np
from scipy.linalg import expm
import sympy as sp

from .five import doublets
from ..weak_reactions.cascade import CAMERA, RUNS, records


HERE = Path(__file__).resolve().parent


def wire(camera, setup, attachment, probe):
    graph = records(camera)[0]
    chain = setup["chain"]
    base = chain[2]
    tree = nx.bfs_tree(graph, base, sort_neighbors=sorted)
    assert tree.has_edge(chain[attachment], probe)
    members = set()
    for x in [probe, *chain, *setup["references"]]:
        members.update(nx.shortest_path(tree, base, x))
    tree = tree.subgraph(members)
    loops = setup["loops"]
    for i, route in enumerate(loops):
        assert route[0] == chain[i + 1] and route[-1] == chain[i]
        assert all(graph.has_edge(a, b) for a, b in zip(route, route[1:]))
    return dict(
        sites=sorted(tree),
        tree=list(map(list, sorted(tree.edges))),
        chain=chain,
        probe=probe,
        references=setup["references"],
        halo=setup["halo"],
        loops=loops,
        attachment=attachment,
    )


def fields(layout):
    # Orient the incidence at smaller address. Use twice the raw electric thirds.
    owners = set(layout["sites"])
    sub = nx.Graph(layout["tree"])
    root = layout["chain"][2]
    loops = [[x, *route] for x, route in zip(layout["chain"], layout["loops"])]
    edges = set(tuple(sorted(e)) for e in sub.edges)
    for loop in loops:
        owners.update(loop)
        edges.update(tuple(sorted(e)) for e in zip(loop, loop[1:]))
    edges = sorted(edges)
    path = [tuple(sorted(e)) for e in zip(layout["chain"], layout["chain"][1:])]
    outside = [j for j, e in enumerate(edges) if e not in path]
    d = sp.Matrix(
        [[int(x == a) - int(x == b) for a, b in edges] for x in sorted(owners)]
    )
    # Enforce every Gauss constraint via the square tree incidence including one grounded node.
    interior = sorted(set(sub) - {root})
    tree_ids = [j for j, (a, b) in enumerate(edges) if sub.has_edge(a, b)]
    inverse = d[[sorted(owners).index(x) for x in interior], tree_ids].inv()
    shift = sp.zeros(len(edges), 1)
    for loop, q in zip(loops, [-3, 3, -3, -3], strict=True):
        for a, b in zip(loop, loop[1:]):
            shift[edges.index(tuple(sorted([a, b])))] += q if a < b else -q
    assert d * shift == sp.zeros(len(owners), 1)

    def solve(word):
        source = dict.fromkeys(layout["references"], 2)
        for x, code in zip([*layout["chain"], layout["probe"]], word, strict=True):
            source[x] = -6 if code == 5 else 0
        flux = shift.copy()
        for j, value in zip(
            tree_ids,
            inverse * sp.Matrix([source.get(x, 0) for x in interior]),
            strict=True,
        ):
            flux[j] += value
        assert d * flux == sp.Matrix([source.get(x, 0) for x in sorted(owners)])
        exterior = sum(flux[j] ** 2 for j in outside)
        direct = []
        for a, b in zip(layout["chain"], layout["chain"][1:]):
            index = edges.index(tuple(sorted([a, b])))
            direct.append(int(flux[index]) * (1 if a < b else -1))
        return flux, int(exterior), direct

    return solve


def order_reading(words, fluxes, inputs, arm, branch):
    # Compare (U† A U) B with B (U† A U) on disjoint endpoints.
    assert not set(arm) & set(branch)

    def swapped(i, link):
        w = list(words[i])
        a, b = link
        w[a], w[b] = w[b], w[a]
        return words.index(tuple(w))

    phases = []
    for i, flux in enumerate(fluxes):
        a, b = swapped(i, arm), swapped(i, branch)
        j = swapped(a, branch)
        assert j == swapped(b, arm)
        da, db = fluxes[a] - flux, fluxes[b] - flux
        assert fluxes[j] == flux + da + db
        # The phase difference is h=1/3 times the second finite difference.
        dot = da.dot(db) / 216

        def energy(k):
            return fluxes[k].dot(fluxes[k]) / 144

        shift = (energy(j) - energy(b) - energy(a) + energy(i)) / 3
        assert shift == dot and 6 * shift in [-1, 0, 1]

        # A second calculation counts just the link shared by the two currents.
        # At positions 0,1,2 the first swap changes the amount on the left.
        # At 3,4 and the probe, use the oriented 2 to 3 cut.
        def cut(j):
            return sum(-3 * int(words[j][x] == 5) for x in [0, 1, 2, 5])

        assert (cut(a) - cut(i)) * (cut(b) - cut(i)) == 54 * shift
        phases.append(int(6 * shift))
    probs, clicks = [], []
    for v in inputs.columnspace():
        numerators = [
            sum(v[j] ** 2 for j, z in enumerate(phases) if z == k) for k in (-1, 0, 1)
        ]
        p = [sp.cancel(x / v.dot(v)) for x in numerators]
        assert sum(p) == 1
        real = p[1] + (p[0] + p[2]) * sp.cos(sp.Rational(1, 6))
        imag = (p[2] - p[0]) * sp.sin(sp.Rational(1, 6))
        probs.append(list(map(str, p)))
        clicks.append([round(float((1 + z) / 2), 10) for z in [real, imag]])
    return dict(
        arm=arm,
        branch=branch,
        phase_weights_minus_zero_plus=probs,
        bright_then_quarter_clicks=clicks,
    )


def measure(collider):
    history = json.loads((HERE.parent / "defect_histories/readings.json").read_bytes())
    setup = history["weak_response"]
    assert history["manifests"] == RUNS
    camera = (collider / CAMERA).read_bytes()
    assert sha256(camera).hexdigest() == history["digests"]["camera"]
    chain = setup["chain"]
    charged = [
        tuple(4 if j in pair else 5 for j in range(5)) + (4,)
        for pair in combinations(range(5), 2)
    ]
    words = charged + [tuple(9 - z for z in w) for w in charged]
    _, _, modes = doublets()
    initial = modes.col_join(sp.zeros(10, 3))
    partner = sp.zeros(10, 3).col_join(modes)
    measured = []
    phases = []
    for case in setup["neutral_electric_comparison"]:
        probe, attach = case["probe"], case["attachment"]
        layout = wire(json.loads(camera)["nodes"], setup, attach, probe)
        if attach == 2:
            for key in layout:
                assert layout[key] == setup[key]
        raw = json.loads(
            subprocess.check_output(
                ["node", HERE.parent / "defect_histories/probe.mjs", collider],
                input=json.dumps(layout).encode(),
            )
        )
        assert raw["wasm"] == history["digests"]["wasm"]
        table = {tuple(row["word"]): row for row in raw["columns"]}
        assert sorted(table) == sorted(words)
        solve = fields(layout)
        outside = []
        fluxes = []
        transfer = sp.zeros(20)
        for i, w in enumerate(words):
            f, e, inside = solve(w)
            assert table[w]["twicePathFlux"] == inside
            if i >= 10:
                assert F(sum(x * x for x in inside), 144) == F(
                    case["neutral_path_work"][i - 10]
                )
            outside.append(e)
            fluxes.append(f)
            for output in table[w]["outputs"]:
                transfer[words.index(tuple(output)), i] += 1
        assert len(set(outside[:10])) == len(set(outside[10:])) == 1
        assert outside[0] == 442 and transfer == transfer.T
        assert (
            transfer * initial == 2 * initial + partner
            and transfer * partner == 2 * partner + initial
        )
        field = sp.diag(*(f.dot(f) / 144 for f in fluxes))
        assert field * initial == initial * sp.Rational(478, 144)
        differences = [2 * (e - field[10, 10]) for e in field.diagonal()[10:]]
        assert all(x.is_Integer for x in differences)
        returns = (
            modes.T * sp.diag(*[(-1) ** (int(x) % 2) for x in differences]) * modes
        )
        exact = [
            [
                str(
                    sp.cancel(
                        returns[i, j] ** 2
                        / (modes[:, i].dot(modes[:, i]) * modes[:, j].dot(modes[:, j]))
                    )
                )
                for j in range(3)
            ]
            for i in range(3)
        ]
        assert exact == case["after_one_turn"]
        probe_meter = (5 * sp.eye(20) - transfer) / 2
        h = field + probe_meter
        # Two independent double-precision evaluations of the full joint propagation.
        basis = np.asarray(initial, dtype=float)
        basis /= np.linalg.norm(basis, axis=0)
        targets = np.asarray(partner, dtype=float)
        targets /= np.linalg.norm(targets, axis=0)
        matrix = np.asarray(h, dtype=float)
        evolved = expm(-1j * np.pi * matrix) @ basis
        w, v = np.linalg.eigh(matrix)
        check = v @ (np.exp(-1j * np.pi * w[:, None]) * (v.T @ basis))
        assert np.max(np.abs(check - evolved)) < 1e-11
        assert np.max(np.abs(evolved.conj().T @ evolved - np.eye(3))) < 1e-11
        direct = abs(targets.T @ evolved) ** 2
        all_lower = np.sum(abs(evolved[10:, :]) ** 2, axis=0)
        other = all_lower - np.sum(direct, axis=0)
        assert min(other) > -1e-12
        measured.append(
            dict(
                probe=probe,
                attachment=attach,
                charged_exterior_times_144=outside[0],
                neutral_exterior_times_144=outside[10],
                neutral_one_turn=exact,
                probability_same_tag_at_pi=np.diag(direct).round(10).tolist(),
                all_tags_at_pi=direct.T.round(10).tolist(),
                outside_three_at_pi=np.maximum(0, other).round(10).tolist(),
                probe_lower_at_pi=all_lower.round(10).tolist(),
            )
        )
        if attach == 2:
            for arm, branch in [((0, 3), (5, 4)), ((0, 1), (5, 4)), ((0, 4), (3, 5))]:
                phases.append(order_reading(words, fluxes, initial, arm, branch))
    assert [m["neutral_exterior_times_144"] for m in measured] == [478, 454, 406]
    assert phases[1]["bright_then_quarter_clicks"] == [[1.0, 0.5]] * 3
    assert (
        phases[0]["phase_weights_minus_zero_plus"]
        == phases[2]["phase_weights_minus_zero_plus"]
    )
    assert len({c[1] for c in phases[0]["bright_then_quarter_clicks"]}) == 3
    return dict(
        release=history["release"],
        manifests=RUNS,
        digests=history["digests"],
        path=chain,
        phase_units="1/6 radian",
        pulse_and_electric_work=measured,
        order=phases,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.dumps(measure(args.collider), indent=2) + "\n"
    if args.verify:
        assert result == (HERE / "probe_energy.json").read_text()
        print(
            "Verified all exterior work, six-site order phases and simultaneous probe weights."
        )
    else:
        print(result, end="")
