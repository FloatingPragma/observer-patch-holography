"""Does a coherent turn at fixed charge coincide with a turn of the native sky?"""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess

import networkx as nx
import numpy as np
import sympy as sp
from scipy.linalg import expm

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from .....electric import CHARGE_THIRDS, swap_term
from ..weak_reactions.cascade import CAMERA, RUNS, records
from .columns import exchange_map
from .seven import ARMS, DOWN, EDGES, HERE, IDENTITY, WORDS, candidates, release_matrix

SQ = sp.sqrt(2)
X = sp.Matrix([[0, 1], [1, 0]])
Y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
Z = sp.diag(1, -1)
UNIT = sp.eye(2)
PAULI = (X, Y, Z)
Q = [np.diag([int(w[i] == DOWN) for w in WORDS]) for i in range(7)]


def native(collider, layouts):
    raw = subprocess.check_output(
        ["node", HERE / "sky_native.mjs", collider],
        input=json.dumps(dict(words=WORDS, layouts=layouts)).encode(),
    )
    check = json.loads(raw)
    master = json.loads((HERE / "native.json").read_bytes())
    assert (
        check["wasm"] == master["wasm_sha256"]
        and check["reader"] == master["reader_sha256"]
    )
    swaps = {}
    for data, layout in zip(check["layouts"], layouts, strict=True):
        assert data["hub"] == layout["core_H_Ai_Ao_Bi_Bo_Ci_Co"][0]
        assert (
            check["camera"] == layout["archive_camera_sha256"]
            and RUNS == layout["manifests"]
        )
        for i, j, targets in data.pop("swaps"):
            matrix = IDENTITY[
                :, [WORDS.index(tuple(map(int, word))) for word in targets]
            ]
            assert np.array_equal(matrix, exchange_map(WORDS, i, j))
            swaps[i, j] = matrix
    assert len(swaps) == 21
    return check, swaps


def geometry(layout):
    ports = [x[3] for x in layout["rank_receipts_and_ports"][::2]]
    slow = oriented_cell_frames()[0][:, ports]
    gram = (slow.T * slow).applyfunc(sp.simplify)
    gram = (gram / gram[0, 0]).applyfunc(sp.simplify)
    root = sp.sqrt(5)
    desired = sp.eye(3) * (1 + root / 5) - sp.ones(3) * root / 5
    assert (gram - desired).applyfunc(sp.simplify) == sp.zeros(3)
    assert gram.det().simplify() == 2 * (5 - root) / 25
    return dict(
        ports=ports,
        distinct_axis_dot="-sqrt(5)/5",
        smallest_gram_eigenvalue="1-2/sqrt(5)",
        required_same_sign_overlap="(1-1/sqrt(5))/2",
        real_reader_max_error_at_least="(1-2/sqrt(5))/4",
    )


def exact(block, z, x, arm, near, odd, exchanges):
    """Use the integer columns and all signed swaps. No two-level truncation for invariance."""
    lift = sp.Matrix(block) * sp.diag(1 / sp.sqrt(96), 1 / sp.sqrt(192))
    assert lift.T * lift == UNIT

    def compress(m):
        return (lift.T * sp.Matrix(m) * lift).applyfunc(sp.simplify)

    assert sp.Matrix(z) * lift == lift * (4 * UNIT - Z)
    assert sp.Matrix(x) * lift == lift * (8 * UNIT + 2 * SQ * X)
    assert compress(near) == 4 * UNIT - Z / 2
    a, b, c = arm
    assert compress(odd[a]) == UNIT
    for j, sign in [(b, -1), (c, 1)]:
        assert compress(odd[j]) == 3 * UNIT / 2 - Z / 2 + sign * SQ * X
    # Individual detector means and a derivative from the actual nearest contacts.
    assert compress(Q[0]) == (2 * UNIT + Z) / 3
    for j, sign in [(b, 1), (c, -1)]:
        for site in ARMS[j]:
            assert compress(Q[site]) == 7 * UNIT / 12 - Z / 12 + sign * SQ * X / 6
    assert all(compress(Q[i]) == UNIT / 2 for i in ARMS[a])
    diff = Q[ARMS[b][0]] - Q[ARMS[c][0]]
    assert 3 * compress(diff) / SQ == X
    assert (3 * sp.I / (2 * SQ) * compress(near @ diff - diff @ near)).applyfunc(
        sp.simplify
    ) == Y
    # The leading charge loss survives adding any real diagonal to the local release.
    # (I-Q_H)H|+> controls this coefficient, and (I-Q_H) D|+>=0.
    assert np.array_equal(Q[0] @ block[:, 0], block[:, 0])
    escaping = (IDENTITY - Q[0]) @ near @ block[:, 0]
    assert Fraction(int(escaping @ escaping), 4 * 96) == Fraction(5, 24)
    # The bright rays of the two other arm comparators coincide with the
    # dim rays of their respective arm charge comparisons.
    pb, pc = [compress(odd[i]) / 3 for i in (b, c)]
    assert all(t**2 == t and t.trace() == 1 for t in [pb, pc])
    assert sp.trace(pb * pc) == sp.Rational(1, 9)
    # Under exchange of whole arms the order columns are even and odd.
    flip = (
        exchanges[tuple(sorted((ARMS[b][0], ARMS[c][0])))]
        @ exchanges[tuple(sorted((ARMS[b][1], ARMS[c][1])))]
    )
    assert compress(flip) == Z
    assert Z * X == -X * Z == sp.I * Y
    assert all(
        (r * s + s * r) == (2 * UNIT if i == j else 0 * UNIT)
        for i, r in enumerate(PAULI)
        for j, s in enumerate(PAULI)
    )


def axes_after(h, u, t):
    # Compare the mean of two independent single-site counters per arm.
    # The bright direction of a two-outcome effect means its larger-eigenvalue ray.
    stage = expm(-1j * t * h) @ u
    axes = []
    for i, j in ARMS:
        effect = stage.conj().T @ ((Q[i] + Q[j]) @ stage) / 2
        axes.append(
            [
                effect[0, 1].real,
                -effect[0, 1].imag,
                (effect[0, 0] - effect[1, 1]).real / 2,
            ]
        )
    axes = np.asarray(axes)
    n = np.linalg.norm(axes, axis=1)
    assert min(n) > 1e-6
    unit = axes / n[:, None]
    overlaps = (1 + (unit @ unit.T)[np.triu_indices(3, 1)]) / 2
    return dict(
        half_diameters=n.round(9).tolist(),
        singular_values=np.linalg.svd(axes, compute_uv=False).round(9).tolist(),
        bright_overlaps_AB_AC_BC=overlaps.round(9).tolist(),
    )


def record(u, z, t):
    exp = expm(-1j * t * z) @ u
    overlap = u.conj().T @ exp
    assert (
        np.linalg.norm(overlap - np.diag(np.exp(-1j * t * np.array([1.5, 2.5]))))
        < 1e-10
    )
    bright = (1 + np.trace(overlap).real / 2) / 2
    assert -1e-12 <= bright <= 1 + 1e-12
    return dict(
        action_over_pi=round(t / np.pi, 6),
        mean_plus_probability=round(float(bright), 12),
    )


def order_test(z, x, u, hx, field=None):
    # Impose no final selection. A detector sees the two complete outgoing arms.
    if field is not None:
        z, x = z + field, x + field
    p = expm(-1j * np.pi * z)
    q = expm(-1j * hx * x)
    a, b = p @ q @ u, q @ p @ u
    overlap = a.conj().T @ b
    bright = (np.eye(2) + (overlap + overlap.conj().T) / 2) / 2
    values = np.linalg.eigvalsh(bright)
    assert min(values) >= -1e-10 and max(values) <= 1 + 1e-10
    return values.round(10).tolist()


def orientations(layout, swaps, columns):
    counts = layout["nearest"]["distal_positive_thirds"]

    # Twice each generator, so the operator checks above use only integers and radicals.
    def contacts(edges):
        return sum(IDENTITY - swaps[tuple(sorted(e))] for e in edges)

    odd = [contacts([(0, a), (0, b)]) for a, b in ARMS]
    z = sum(odd)
    near = contacts(EDGES)
    h = release_matrix(counts)
    field = (h - 9 * near) / 36
    assert np.array_equal(field, np.diag(np.diag(field)))
    a_record = []
    for a in range(3):
        b, c = (a + 1) % 3, (a + 2) % 3
        x = 2 * odd[c] + contacts(product(ARMS[b], ARMS[c]))
        block = columns[:, 2 * a : 2 * a + 2]
        exact(block, z, x, (a, b, c), near, odd, swaps)
        u = block / np.sqrt([96, 192])
        zm, xm = z / 2, x / 2
        half = np.pi / (2 * np.sqrt(2))
        assert np.linalg.norm(order_test(zm, xm, u, half)) < 1e-9
        assert np.allclose(
            order_test(zm, odd[c] / 2, u, 2 * np.pi / 3), [1 / 9, 1 / 9], atol=1e-9
        )
        # Keeping all three ordinary arm comparisons at an extra half gain
        # shifts the period phase, and leaves the order contrast unchanged.
        changed = zm + contacts(ARMS) / 4
        assert np.linalg.norm(expm(-2j * np.pi * changed) @ u - u) < 1e-10
        assert np.linalg.norm(order_test(changed, xm, u, half)) < 1e-9
        release = expm(-2j * np.pi * (zm + field)) @ u
        moved = u.T @ release
        a_record.append(
            dict(
                tag="ABC"[a],
                c4_plus_at_one_period=((1 + np.real(np.diag(moved))) / 2)
                .round(9)
                .tolist(),
                c4_lost_from_pair=(1 - np.sum(abs(moved) ** 2, axis=0))
                .round(9)
                .tolist(),
                c4_order_bright_range=order_test(zm, xm, u, half, field),
                c4_nearest_arm_readings={
                    str(round(t, 9)): axes_after(near / 2 + field, u, t)
                    for t in (1 / 3, 1, 2)
                },
            )
        )
    return dict(
        hub=layout["core_H_Ai_Ao_Bi_Bo_Ci_Co"][0],
        geometry=geometry(layout),
        positive_reference_counts=counts,
        charged_comparisons=a_record,
        parked_electric_common_fringe=[
            record(u, zm, p * np.pi) for p in [0, 0.5, 1, 1.5, 2, 4]
        ],
    )


def packet_exchange(collider, layouts, columns):
    """Exchange seven weak sites and nine positive thirds on one enrolled tree.

    The two arms read the same exterior charges. On a tree a flux change is
    fixed by its divergence. Verify the actual permutation including intermediates.
    """
    graph = records(json.loads((collider / CAMERA).read_bytes())["nodes"])[0]
    trees, endpoints = [], []
    for layout in layouts:
        core = layout["core_H_Ai_Ao_Bi_Bo_Ci_Co"]
        positive = layout["nearest"]["positive_reference_paths"]
        tree = nx.Graph((core[i], core[j]) for i, j in EDGES)
        for route in positive:
            nx.add_path(tree, route)
        trees.append(tree)
        endpoints.append(core + [p[-1] for p in positive[:9]])
    assert not (set(trees[0]) & set(trees[1]))
    _, paths = nx.multi_source_dijkstra(graph, sorted(trees[0]))
    join = min((paths[v] for v in trees[1]), key=lambda p: (len(p), p))
    tree = nx.compose(*trees)
    nx.add_path(tree, join)
    assert nx.is_tree(tree)
    origin = {x: x for x in tree}
    steps = []
    for x, y in zip(*endpoints, strict=True):
        p = nx.shortest_path(tree, x, y)
        route = list(zip(p, p[1:]))
        for i, j in route + route[-2::-1]:
            assert graph.has_edge(i, j)
            origin[i], origin[j] = origin[j], origin[i]
            steps.append((i, j))
    assert all(
        origin[x] == y and origin[y] == x for x, y in zip(*endpoints, strict=True)
    )
    assert all(origin[x] == x for x in set(tree) - set(sum(endpoints, [])))
    for x, y in product(range(7), repeat=2):
        t = swap_term(x, y)
        assert (t.left, t.right, t.amplitude, t.flux) == (
            y,
            x,
            1,
            CHARGE_THIRDS[y] - CHARGE_THIRDS[x],
        )

    def overlap(pair):
        return str(Fraction(int(np.sum(pair * pair.T)), int(np.sum(pair**2))))

    singles = [overlap(np.outer(p, p)) for p in columns.T]
    anti = np.outer(columns[:, 0], columns[:, 1])
    assert singles == ["1"] * 6 and overlap(anti - anti.T) == "-1"
    return dict(
        ordered_cuts=endpoints,
        spanning_connector=join,
        tree_owners=len(tree),
        swap_count=len(steps),
        step_sha256=sha256(json.dumps(steps).encode()).hexdigest(),
        symmetric_contrast=singles,
        correlated_control=overlap(anti - anti.T),
    )


def experiment(collider):
    archive = (HERE / "seven.json").read_bytes()
    fixture = json.loads(archive)
    layouts = [fixture, fixture["archived_three_births"]]
    _, columns, _ = candidates()
    assert columns.tolist() == fixture["integer_columns"]
    checked, swaps = native(collider, layouts)
    return dict(
        release="20261203-electric-seams-v1",
        manifests=RUNS,
        input_seven_sha256=sha256(archive).hexdigest(),
        collider=checked,
        checked_generators_in_each_pair=dict(
            HZ="2 I - Z/2",
            HX="4 I + sqrt(2) X",
            nearest_projection="2 I - Z/4",
            initial_hub_loss_at_plus="(5/24) t^2 + O(t^4)",
            periodicity_against_idle=["-1", "+1"],
            with_extra_half_arm_gain=["+1", "+1"],
            opposite_order_bright="0",
            one_arm_replacement_bright="1/9",
            hub_lower="(2+Z)/3",
            inner_B_minus_C="sqrt(2) X / 3",
            first_derivative_B_minus_C="sqrt(2) Y / 3",
        ),
        plans=[orientations(layout, swaps, columns) for layout in layouts],
        block_exchange=packet_exchange(collider, layouts, columns),
        scope="Commissioned turn exposures and computed probabilities. A common exterior phase cancels between matched arms. c4 comparisons keep all six active seam terms, with free face steps held.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    raw = json.dumps(experiment(args.collider), indent=2) + "\n"
    if args.verify:
        assert raw == (HERE / "sky.json").read_text()
        print(
            "Verified seven-site calibrated internal turns, physical aperture and exchange controls."
        )
    else:
        print(raw, end="")
