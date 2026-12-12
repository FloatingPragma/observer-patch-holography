"""Probe the tagged five-site channels with common turns, cubic filters and whole exchanges."""

import argparse
from fractions import Fraction
from hashlib import sha256
import importlib.util
from itertools import combinations, permutations, product
import json
from pathlib import Path

import networkx as nx
import numpy as np

from .....electric import CHARGE_THIRDS, swap_term
from .....openwave.premises.spin_and_exchange.lifts import registered_float_turns
from ..defect_histories.track import prepared
from ..weak_reactions.cascade import CAMERA, RUNS, local_rows, records
from .measure import DOWN, UP, column, switch
from .rigidity import symmetry_bound

HERE = Path(__file__).resolve().parent
SOURCE = (1569393264, 1569393220, 1569393544, 1569393547, 1569393545)
BRANCH = 1569393592
PARTNER = (1569393550, 1569393551, 1569393548, 1569393537, 1569392770)
BASIS = list(product((UP, DOWN), repeat=5))
CERT = HERE.parents[3] / "coupled/gauge/atomic-rechart.json"


def sources(collider, archive):
    raw = (collider / CAMERA).read_bytes()
    camera = json.loads(raw)["nodes"]
    if archive is not None:
        local_rows(archive, camera)
    graph = records(camera)[0]
    path = SOURCE + PARTNER
    assert all(graph.has_edge(a, b) for a, b in zip(path, path[1:]))
    assert graph[SOURCE[2]][BRANCH]["rank"] == 32
    assert graph.nodes[BRANCH]["opening"] == DOWN
    assert [graph.nodes[x]["opening"] for x in SOURCE] == [0, 6, 0, 6, 0]
    d = nx.single_source_shortest_path_length(graph, SOURCE[2])
    refs = [x for x in sorted(d, key=lambda x: (d[x], x)) if graph.nodes[x]["q"] == 1][
        :18
    ]
    assert set(refs).isdisjoint(path)
    assert len(refs) == 18
    shots = {}
    for code in (UP, DOWN):
        raw_columns = [
            column(BASIS, prepared(graph, SOURCE, {SOURCE[i]: code})) for i in (0, 2, 4)
        ]
        tagged = np.stack(raw_columns, axis=1) @ np.array(
            [[2, 0, 0], [1, 1, 1], [0, 0, 2]]
        )
        assert np.array_equal(tagged.T @ tagged, np.diag([12, 4, 12]))
        for i, w in enumerate(BASIS):
            if w.count(DOWN) != 2 + int(code == DOWN):
                assert not any(tagged[i])
        shots[code] = tagged
    for i, w in enumerate(BASIS):
        reverse_codes = tuple(UP if s == DOWN else DOWN for s in w)
        assert np.array_equal(shots[UP][i], shots[DOWN][BASIS.index(reverse_codes)])
    return shots, {
        "ldc_camera_sha256": sha256(raw).hexdigest(),
        "run_manifests": RUNS,
        "source": SOURCE,
        "adjacent_copy_on_fresh_replica": PARTNER,
        "path_ranks": [graph[a][b]["rank"] for a, b in zip(path, path[1:])],
        "side_leaf": BRANCH,
        "side_rank": 32,
        "positive_reference_owners": refs,
    }


def permuted(p, columns):
    return columns[[BASIS.index(tuple(w[i] for i in p)) for w in BASIS]]


def address_turns(charged):
    # Integer matrix Q/12 is the projector onto the three tagged columns.
    q = charged @ np.diag([1, 3, 1]) @ charged.T
    matrices = {}
    for p in permutations(range(5)):
        moved = permuted(p, charged)
        if np.array_equal(q @ moved, 12 * moved):
            inner = np.diag([1, 3, 1]) @ charged.T @ moved
            assert not (inner % 12).any()
            matrices[p] = inner // 12
    assert len(matrices) == 8
    assert not any(np.array_equal(m, -np.eye(3)) for m in matrices.values())
    first = matrices[(1, 0, 2, 3, 4)]
    flip = matrices[(4, 3, 2, 1, 0)]
    relation = first @ flip @ first @ flip
    assert np.array_equal(relation, np.diag([-1, 1, -1]))
    return {
        "orders_preserving_three_columns": len(matrices),
        "first_swap": first.tolist(),
        "reverse_the_path": flip.tolist(),
        "opposite_orders_relative": relation.tolist(),
        "permutations_acting_as_negative_identity_on_all": 0,
    }


def tensor_power(matrix, n):
    result = np.ones((1, 1), dtype=complex)
    for _ in range(n):
        result = np.kron(result, matrix)
    return result


def common_turns(shots):
    rotations, h = registered_float_turns()
    rows = json.loads(CERT.read_bytes())["port_maps_and_native_word_witnesses"]
    assert len(rows) == 60
    lower, upper = shots[DOWN], shots[UP]
    weights = []
    for row in rows:
        for word in row["vertex_generator_words"]:
            u = np.eye(2, dtype=complex)
            for port in word:
                u = rotations[port, 3:, 3:] @ u
            np.testing.assert_allclose(np.linalg.det(u), 1, atol=1e-12)
            for j, column_set in enumerate([upper, lower]):
                moved = tensor_power(u, 5) @ column_set
                np.testing.assert_allclose(
                    moved, u[0, j] * upper + u[1, j] * lower, atol=2e-12
                )
            weights.append(abs(u[1, 1]) ** 2)
    assert len(weights) == 120
    assert np.isclose(np.mean(weights), 0.5)
    assert sum(np.isclose(weights, 1)) == 4
    return -h[:, 3:, 3:], {
        "certificate_sha256": sha256(CERT.read_bytes()).hexdigest(),
        "signed_maps": len(weights),
        "fixed_charge_for_the_complete_map": 4,
        "average_three_lower_probability": "1/2",
        "per_channel_amplitude_after_returning_charge": "the same lower-to-lower weak matrix element",
    }


def exact_triangle(collider):
    # LDC gives the actual gate projectors over Q(zeta_60). The independent
    # carrier implementation below builds its rays in the RER port order.
    path = collider / "docs/data/evidence/checks/gauge_route_check.py"
    spec = importlib.util.spec_from_file_location("ldc_gauge", path)
    ldc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ldc)
    slow, _, projectors, _, _ = ldc.geometry_and_currents()

    def adjacent(a, b):
        return sum(x * y for x, y in zip(slow[a], slow[b])) * ldc.ROOT5 == ldc.FIELD.one

    weak = [q for _, q in projectors]
    faces = 0
    radius = (ldc.ZETA**6 - ldc.ZETA**-6) / ldc.IMAG
    norm = (ldc.ROOT5 - 1) / (2 * radius)
    assert norm * norm == (1 - ldc.ROOT5 / 5) / 2
    for a, b, c in combinations(range(12), 3):
        if not (adjacent(a, b) and adjacent(a, c) and adjacent(b, c)):
            continue
        determinant = ldc.matrix([slow[a], slow[b], slow[c]]).det()
        oriented = 2 * (ldc.ZETA**12 - ldc.ZETA**-12) / (5 * ldc.IMAG)
        assert determinant in (oriented, -oriented)
        if determinant == -oriented:
            b, c = c, b
        value = ldc.trace(weak[a] * weak[b] * weak[c])
        assert value == norm**3 * ldc.ZETA**21
        assert value**3 == norm**9 * ldc.ZETA**3
        faces += 1
    assert faces == 20
    return sha256(path.read_bytes()).hexdigest()


def radial(collider, q, charged):
    from model.experiments.joined_seam.current_epoch import (
        CELL_SEAMS,
        oriented_cell_frames,
    )

    slow = np.array(oriented_cell_frames()[0], dtype=float).T
    slow /= np.linalg.norm(slow, axis=1)[:, None]
    eigenrays = np.stack([np.linalg.eigh(proj)[1][:, -1] for proj in q])
    links = eigenrays.conj() @ eigenrays.T
    adjacency = np.zeros((12, 12))
    for a, b in CELL_SEAMS:
        adjacency[a, b] = adjacency[b, a] = 1
    triple = adjacency * links**3
    vals, basis = np.linalg.eigh(triple)
    top = basis[:, -2:]
    kernel = top @ top.conj().T
    assert vals[-3] < vals[-2] - 0.01
    np.testing.assert_allclose(vals[-2], vals[-1], atol=1e-12)
    np.testing.assert_allclose(
        36 * abs(kernel) ** 2, (1 + slow @ slow.T) / 2, atol=1e-12
    )
    faces = []
    for a, b, c in combinations(range(12), 3):
        if not (adjacency[a, b] and adjacency[b, c] and adjacency[a, c]):
            continue
        if np.linalg.det(slow[[a, b, c]]) < 0:
            b, c = c, b
        phase = np.angle(links[a, b] * links[b, c] * links[c, a])
        np.testing.assert_allclose(phase, 7 * np.pi / 10, atol=1e-12)
        faces.append((a, b, c))
    assert len(faces) == 20

    # Test all ten choices of three sites. On the complete fixed-charge
    # sector, the remaining two sites are ungated and keep their sharp codes.
    # Same number of lower readings on the triple on both sides is forced.
    active = [i for i, w in enumerate(BASIS) if w.count(DOWN) == 3]
    diagonal = charged[active] / np.sqrt([12, 4, 12])
    first = []
    for subset in combinations(range(5), 3):
        matrices = []
        for proj in q:
            total = np.ones((1, 1), dtype=complex)
            for site in range(5):
                total = np.kron(total, proj if site in subset else np.eye(2))
            compressed = total[np.ix_(active, active)]
            np.testing.assert_allclose(compressed.imag, 0, atol=1e-12)
            assert np.min(compressed.real) > -1e-13
            matrices.append(compressed.real)
        for x, y in combinations(matrices, 2):
            np.testing.assert_allclose(x @ y, y @ x, atol=1e-12)
        for a, b, c in faces:
            hold = matrices[a] @ matrices[b] @ matrices[c] @ matrices[a]
            vals = np.linalg.eigvalsh(hold)
            assert np.min(vals) > -1e-13 and np.max(vals) > 1e-8
        if subset == (0, 2, 4):
            for p in (0, 1, 2):
                rate = np.diag(diagonal.T @ matrices[p] @ diagonal)
                first.append(
                    {"port": p, "radial_yes_probability": np.round(rate, 12).tolist()}
                )
    return {
        "ldc_exact_detector_sha256": exact_triangle(collider),
        "faces": len(faces),
        "native_one_ray_phase": "7 pi/10",
        "three_equal_rays_principal_phase": "pi/10",
        "coherent_cube_top_multiplicity": 2,
        "slow_half_angle_test_pairs": 144,
        "with_charge_return_every_step": {
            "subsets": 10,
            "oriented_triangles_checked": 200,
            "held_charge_closed_phase_for_nonzero_return": 0,
        },
        "first_radial_read_on_original_vacancy_triple": first,
    }


def lower_comparison(words):
    lower = sorted(
        {
            w[:j] + (DOWN,) + w[j + 1 :]
            for w in words
            for j, x in enumerate(w)
            if x == UP
        }
    )
    return np.array(
        [
            [
                sum(
                    code == UP and w[:j] + (DOWN,) + w[j + 1 :] == out
                    for j, code in enumerate(w)
                )
                for w in words
            ]
            for out in lower
        ],
        dtype=np.int64,
    )


def exchange_map(words, a, b):
    idx = {w: i for i, w in enumerate(words)}
    return np.eye(len(words), dtype=np.int64)[[idx[switch(w, a, b)] for w in words]]


def rank_by_flags(words, pairs):
    import sympy as sp

    lowering = lower_comparison(words)
    counts = {}
    for flags in product((-1, 1), repeat=len(pairs)):
        matrices = [lowering]
        for sign, (left, right) in zip(flags, pairs, strict=True):
            matrices.append(
                exchange_map(words, left, right)
                - sign * np.eye(len(words), dtype=np.int64)
            )
        rank = sp.Matrix(np.vstack(matrices)).rank()
        label = "".join("odd " if sign < 0 else "even " for sign in flags).strip()
        counts[label] = len(words) - rank
    assert sum(counts.values()) == len(words) - sp.Matrix(lowering).rank()
    return counts


def physical_exchange(charged):
    # A common balanced reference, with charge counted from right to left
    # along the active path. The other cuts stay parked on both arms.
    words = [w for w in BASIS if w.count(DOWN) == 3]
    basis = charged[[BASIS.index(w) for w in words]]
    path = [i for j in range(5) for i in range(4 + j, j - 1, -1)]
    assert len(path) == 25

    def arms(w):
        return [-sum(CHARGE_THIRDS[x] for x in w[i + 1 :]) for i in range(9)]

    exchange = {}
    for a, b in product(words, repeat=2):
        current = a + b
        e = arms(current)
        for i in path:
            t = swap_term(current[i], current[i + 1], e[i])
            assert t.amplitude == 1
            current = switch(current, i, i + 1)
            e[i] = t.flux
            assert e == arms(current)
        assert current == b + a
        exchange[(a, b)] = (current[:5], current[5:])

    def contrast(d):
        moved = {exchange[k]: v for k, v in d.items()}
        return str(
            Fraction(
                sum(value * moved[k] for k, value in d.items()),
                sum(x * x for x in d.values()),
            )
        )

    bank = [
        {
            (a, b): int(basis[i, k] * basis[j, k])
            for (i, a), (j, b) in product(enumerate(words), repeat=2)
        }
        for k in range(3)
    ]
    anti = {
        (a, b): int(basis[i, 0] * basis[j, 1] - basis[i, 1] * basis[j, 0])
        for (i, a), (j, b) in product(enumerate(words), repeat=2)
    }
    assert [contrast(d) for d in bank] == ["1"] * 3 and contrast(anti) == "-1"

    # Independently herald the centre and its native side leaf as the two
    # negative charges, the other two leaves as upper singles.
    accepted = [i for i, w in enumerate(words) if w[1:4] == (UP, DOWN, UP)]
    weights = [
        str(Fraction(int(sum(basis[accepted, j] ** 2)), int(sum(basis[:, j] ** 2))))
        for j in range(3)
    ]
    assert weights == ["1/12", "1/4", "1/12"]
    initial = (DOWN, UP, UP, DOWN)
    for order in [(1, 3, 2, 1, 3, 2), (1, 3, 3, 1, 2, 2)]:
        # First move hub to left, branch to right, then undo both transfers.
        sequence = (1, 3, 2) + order + (2, 3, 1)
        current = initial
        electric = [0] * 3
        origin = tuple(range(4))
        for leaf in sequence:
            t = swap_term(current[0], current[leaf], electric[leaf - 1])
            assert t.amplitude == 1
            electric[leaf - 1] = t.flux
            current = switch(current, 0, leaf)
            origin = switch(origin, 0, leaf)
        assert current == initial and not any(electric)
        assert (origin[0], origin[3]) == ((3, 0) if order[2] == 2 else (0, 3))
    return {
        "two_five_site_packets": {
            "native_swaps": len(path),
            "basis_pairs": len(exchange),
            "relative_fringes": [contrast(d) for d in bank],
            "antisymmetric_control": contrast(anti),
        },
        "centre_and_side_leaf": {
            "both_other_leaves_upper_and_centre_lower": weights,
            "conditional_whole_exchange_sign": 1,
        },
        "outer_flags_at_total_weak_doublet": rank_by_flags(words, [(0, 1), (3, 4)]),
    }


def experiment(collider, archive):
    shots, observations = sources(collider, archive)
    q, turns = common_turns(shots)
    return {
        **observations,
        "charged_column_order": ["u0", "u2", "u4"],
        "order_five_test": symmetry_bound(BASIS, shots[DOWN]),
        "fixed_charge_permutations": address_turns(shots[DOWN]),
        "common_weak_word": turns,
        "cube": radial(collider, q, shots[DOWN]),
        "swaps_and_weak_lowering": physical_exchange(shots[DOWN]),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    raw = json.dumps(experiment(args.collider, args.archive), indent=2) + "\n"
    if args.verify:
        assert (HERE / "columns.json").read_text() == raw
        print(
            "Verified the five-site columns, angular filters and independent negative exchanges."
        )
    else:
        print(raw, end="")
