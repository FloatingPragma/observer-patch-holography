"""Which tree distances are determined by a sharp three-tag comparison?"""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import networkx as nx
import sympy as sp

from ..weak_reactions.cascade import CAMERA, RUNS
from ..weak_reactions.packing import matching, tensor, lowering

HERE = Path(__file__).resolve().parent
ARMS = [(0, 1, 2, 3, 4), (5, 6, 7, 8, 4)]
WORDS = list(combinations(range(9), 4))
PAIRS = list(combinations(range(9), 2))


def local(arm):
    i, j, k, fourth, t = arm
    split = matching([(i, j), (k, fourth)])
    double = {
        (i, j): 1,
        (k, fourth): -1,
        (i, t): -1,
        (j, t): -1,
        (k, t): 1,
        (fourth, t): 1,
    }
    return split, {tuple(sorted(pair)): v for pair, v in double.items()}


def supports():
    (x, y), (u, v) = map(local, ARMS)
    cols = [tensor(x, u), tensor(y, u), tensor(x, v)]
    # Reflecting the sign of an entire column has no effect on the reader.
    blocks = sp.Matrix([[col.get(w, 0) for col in cols] for w in WORDS])
    assert blocks.T * blocks == sp.diag(16, 24, 24)
    assert all(sum(int(bool(a)) for a in blocks[i, :]) <= 1 for i in range(len(WORDS)))
    assert not any(lowering(WORDS) * blocks)
    return blocks


def projection():
    tags = supports()
    # On the four-upper sector, constants and one-body terms are already
    # in the span of the pair indicators.
    occ = sp.Matrix([[int(i in w and j in w) for i, j in PAIRS] for w in WORDS])
    assert occ.rank() == 36
    rows = []
    for k in range(3):
        support = [i for i in range(len(WORDS)) if tags[i, k]]
        rows.extend(occ[i, :] - occ[support[0], :] for i in support[1:])
    same = sp.Matrix.vstack(*rows)
    space = sp.Matrix.hstack(*same.nullspace())
    assert not any(same * space)
    prices = occ * space
    averages = (
        sp.diag(sp.Rational(1, 16), sp.Rational(1, 24), sp.Rational(1, 24))
        * (tags.multiply_elementwise(tags)).T
        * prices
    )
    assert averages.rank() == 3
    # Each arm runs through a complete five-label comparison four times.
    checks = 0
    for k, arm in enumerate(ARMS, 1):
        spectator, _ = local(ARMS[2 - k])
        for other in spectator:
            i, j, u, v, t = arm

            def value(a, b):
                return prices[WORDS.index(tuple(sorted((*other, a, b)))), :]

            low = averages[0, :]
            high = averages[k, :]
            assert all(value(a, b) == low for a, b in product((i, j), (u, v)))
            assert all(
                value(a, b) == high
                for a, b in [(i, j), (u, v), *((z, t) for z in arm[:4])]
            )
            assert value(i, j) + value(u, v) - value(i, u) - value(j, v) == 2 * (
                high - low
            )
            assert value(i, j) + value(u, v) - value(i, v) - value(j, u) == 2 * (
                high - low
            )
            assert value(i, t) + value(u, v) - value(i, u) - value(t, v) == high - low
            checks += 1
    # One-body changes alone cannot split the three stationary tags.
    linear = sp.Matrix([[int(i in w) for i in range(9)] for w in WORDS])
    tied = []
    for k in range(3):
        q = [i for i in range(len(WORDS)) if tags[i, k]]
        tied.extend(linear[i, :] - linear[q[0], :] for i in q[1:])
    assert sp.Matrix.vstack(*tied).rank() == 8
    return dict(
        word_count=len(WORDS),
        supports=[16, 24, 24],
        quadratic_dimension=occ.cols,
        preserving_quadratic_dimension=space.cols,
        readable_energy_dimension=averages.rank(),
        preserving_linear_dimension=1,
        complete_five_position_panels=checks,
    )


def edges():
    # For an arbitrary single seam, assign each position to one of two sides.
    # Return dot products of the crossing indicators of the two path pairs.
    rows = {}
    for i, j, k, fourth, t in product((0, 1), repeat=5):
        a = (i - fourth) * (j - k)
        b = (i - k) * (j - fourth)
        c = (i - fourth) * (t - k)
        assert (a, b) in {(0, 0), (1, 1), (0, -1), (-1, 0)}
        rows["".join(map(str, (i, j, k, fourth, t)))] = [a, b, c]
    return rows


def changed_tag():
    """Can a charge and weak preserving observer pulse lower one of the two higher readings?"""
    keys = list(combinations(range(5), 2))
    tags = sp.Matrix([[col.get(w, 0) for col in local(ARMS[0])] for w in keys])
    assert tags.T * tags == sp.diag(4, 6) and not any(lowering(keys) * tags)
    actions = [
        (-1, [(2, 4)]),
        (-2, [(1, 2), (3, 4)]),
        (-1, [(1, 3)]),
        (1, [(1, 3), (2, 4)]),
        (1, [(0, 4), (1, 2)]),
        (-sp.Rational(1, 2), [(0, 1)]),
    ]
    op = sp.zeros(10)
    controls = []
    for c, pairs in actions:
        p = list(range(5))
        for i, j in pairs:
            p[i], p[j] = p[j], p[i]
        swap = sp.zeros(10)
        for j, w in enumerate(keys):
            swap[keys.index(tuple(sorted(p[i] for i in w))), j] = 1
        assert swap == swap.T and swap**2 == sp.eye(10)
        effect = (sp.eye(10) + sp.sign(c) * swap) / 2
        assert effect**2 == effect
        op += 2 * abs(c) * effect
        controls.append(
            dict(gain=int(2 * abs(c)), flag="even" if c > 0 else "odd", pairs=pairs)
        )
    assert op * tags == tags * sp.Matrix([[6, -3], [-2, 6]])
    assert (op - 6 * sp.eye(10)) ** 2 * tags == 6 * tags
    # Require both spectator pairs to be odd, comparing coherently. This
    # switch commutes with all active terms. Test both choices on all words.
    triple = supports()
    for k, arm in enumerate(ARMS, 1):

        def permute(v, pairs):
            move = list(range(9))
            for i, j in pairs:
                move[i], move[j] = move[j], move[i]
            order = [WORDS.index(tuple(sorted(move[i] for i in w))) for w in WORDS]
            return v[order, :]

        before = triple
        other = ARMS[2 - k]
        for a, b in [other[:2], other[2:4]]:
            before = (before - permute(before, [(a, b)])) / 2
        guard = sp.eye(3)
        guard[3 - k, 3 - k] = 0
        assert before == triple * guard
        action = sp.zeros(126, 3)
        for coeff, pairs in actions:
            physical = [(arm[i], arm[j]) for i, j in pairs]
            action += abs(coeff) * before + coeff * permute(before, physical)
        reduced = 6 * guard
        reduced[0, k] = -3
        reduced[k, 0] = -2
        assert action == triple * reduced
    # All individual transposition Hamiltonians together, including signed gains.
    moves = []
    for i, j in keys:
        move = sp.zeros(10)
        p = list(range(5))
        p[i], p[j] = p[j], p[i]
        for k, w in enumerate(keys):
            move[keys.index(tuple(sorted(p[t] for t in w))), k] = 1
        moves.append(move * tags)
    out = sp.eye(10) - tags * sp.diag(sp.Rational(1, 4), sp.Rational(1, 6)) * tags.T
    leakage = sp.Matrix.hstack(*[(out * m).reshape(20, 1) for m in moves])
    for weights in leakage.nullspace():
        result = tags.T * sum((v * m for v, m in zip(weights, moves)), sp.zeros(10, 2))
        assert result[0, 1] == result[1, 0] == 0
    return dict(
        comparisons=controls,
        normalized_diagonal=6,
        normalized_off_diagonal="-sqrt(6)",
        probability="sin(sqrt(6)*t)^2",
        condition="both other pairs odd",
        verified_columns_per_arm=3,
        single_swap_preserving_dimension=10 - leakage.rank(),
    )


def comparison(collider):
    shot = (collider / CAMERA).read_bytes()
    basis = json.loads(
        (HERE.parent / "independent_energy/seven_relay.json").read_bytes()
    )["layout"]
    assert (
        sha256(shot).hexdigest() == basis["camera_sha256"]
        and basis["manifests"] == RUNS
    )
    nodes = json.loads(shot)["nodes"]
    g = nx.Graph()
    for row in nodes:
        for y, s in zip(row[4], row[7], strict=True):
            if y is not None and s:
                g.add_edge(row[0], y)
    anchor = 1569394661
    distances = nx.single_source_shortest_path_length(g, anchor)
    h = max(distances.values())
    tree = nx.bfs_tree(g, anchor, sort_neighbors=sorted).to_undirected()
    x = min(v for v, d in distances.items() if d == h)
    other = nx.single_source_shortest_path_length(tree, x)
    diameter = max(other.values())
    y = min(v for v, d in other.items() if d == diameter)
    assert nx.is_tree(tree) and len(tree) == 10153 and diameter == 186 and h == 94
    bench = json.loads((HERE.parent / "independent_energy/five.json").read_bytes())
    lo, hi = map(lambda x: F(str(x)), bench["lab_gap_fraction"])
    outer = F(591876, 10**7), F(591937, 10**7)
    assert F(10, 169) < outer[0] < lo < F(19, 321) < hi < outer[1] < F(9, 152)
    assert 9 * 169 - 10 * 152 == 1
    # A common reference and a common positive multiplier may be unknown.
    candidates = [
        (p, q)
        for q in range(2, 322)
        for p in range(1, q)
        if outer[0] * q <= p <= outer[1] * q
    ]
    assert candidates == [(19, 321)]
    up = 2 * h
    closest = min(
        (max(lo - F(p, q), F(p, q) - hi, 0), p, q)
        for q in range(2, h + 1)
        for p in range(1, q)
    )
    return dict(
        release=basis["release"],
        manifests=RUNS,
        camera_sha256=sha256(shot).hexdigest(),
        **projection(),
        transition=changed_tag(),
        oriented_edge_terms=edges(),
        lab_fraction=bench["lab_gap_fraction"],
        wider_bounds=list(map(str, outer)),
        first_numerator_and_denominator=list(candidates[0]),
        shortest_required_span_links=642,
        centre=anchor,
        owners_in_component=len(distances),
        eccentricity=h,
        maximum_shortest_tree_span=up,
        maximum_span_with_any_root=2 * up,
        sorted_breadth_first_tree_diameter=diameter,
        diameter_endpoints=[x, y],
        nearest_in_bound=dict(
            p=closest[1], q=closest[2], distance_from_lab_box=float(closest[0])
        ),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    out = json.dumps(comparison(args.collider), indent=2) + "\n"
    if args.verify:
        assert out == (HERE / "readings.json").read_text()
        print("Verified the nine-tag work identities, geometry and denominator.")
    else:
        print(out, end="")
