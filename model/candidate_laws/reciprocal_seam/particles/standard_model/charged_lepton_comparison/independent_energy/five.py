"""Resolve the five weak doublets and all ten joint matter/field words on an enrolled path."""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path
import subprocess

import networkx as nx
import numpy as np
import sympy as sp

from .....openwave.row_13.released_field.frozen_aperture import Aperture
from ..composite_doublets import archive
from ..three_measurements.threshold.measure import (
    MASSES, ERRORS, bracket, gap_fraction, nearest,
)


HERE = Path(__file__).resolve().parent
PATH = [1569393264, 1569393220, 1569393544, 1569393547, 1569393545]
PAIRS = tuple(combinations(range(5), 2))
NAMES = [str(a) + str(b) for a, b in PAIRS]
SCALE = 144  # Twice the raw flux is integral. Divide its square by 4 * 2 * kappa.


def survey(run):
    aperture = Aperture(run)
    graph, _ = aperture.graph([PATH[2]], 6)
    distance = nx.single_source_shortest_path_length(graph, PATH[2])
    positions = np.searchsorted(aperture.ids, np.asarray(sorted(graph), dtype=np.uint64))
    index = dict(zip(sorted(graph), positions))
    assert [int(aperture.rows[index[x], 0]) for x in PATH] == [0, 2, 0, 2, 0]
    references = sorted(
        (x for x in graph if aperture.electric[index[x], 5] == 1),
        key=lambda x: (distance[x], x),
    )[:9]
    assert all(aperture.rows[index[x], 0] == 1 for x in references)
    assert all(distance[x] < 6 for x in references)
    tree = nx.bfs_tree(graph, PATH[2], sort_neighbors=sorted)
    parent_links = [(b, a) for a, b in reversed(list(nx.bfs_edges(tree, PATH[2])))]
    off_path = graph.copy()
    off_path.remove_edges_from(zip(PATH, PATH[1:]))
    returns = [nx.shortest_path(off_path, b, a) for a, b in zip(PATH, PATH[1:])]
    halo = sorted({y for x in PATH for y in graph[x]} - set(PATH))
    schedule = []
    for a, b in sorted({tuple(sorted((x,y))) for x in PATH for y in graph[x]}):
        i, j = index[a], index[b]
        slot = list(aperture.nbr[i]).index(j)
        rank = int.from_bytes(aperture.rows[i, 8+2*slot : 10+2*slot].tobytes(), "little")
        if a in PATH and b in PATH and PATH.index(b) < PATH.index(a):
            a, b = b, a
        schedule.append({"a": a, "b": b, "rank": rank})
    schedule.sort(key=lambda link: link["rank"])
    return dict(path=PATH, halo=halo, references=references, schedule=schedule,
                edges=sorted(tuple(sorted(edge)) for edge in graph.edges),
                parentLinks=parent_links, returns=returns)


def pair_product(i, j, k, l):
    """Two oriented singlet pairs and the remaining lower."""
    ray = sp.zeros(10, 1)
    for a, b in product((i, j), (k, l)):
        sign = (1 if a == i else -1) * (1 if b == k else -1)
        ray[PAIRS.index(tuple(sorted((a, b))))] = sp.Rational(sign, 2)
    return ray


def doublets():
    lowering = sp.Matrix([[int(i in pair) for pair in PAIRS] for i in range(5)])
    prepared = sp.Matrix.hstack(pair_product(1, 2, 3, 4), pair_product(0, 1, 3, 4),
                                pair_product(0, 1, 2, 3))
    basis = sp.Matrix.hstack(prepared, pair_product(0, 3, 1, 2), pair_product(1, 4, 2, 3))
    assert lowering.rank() == basis.rank() == 5
    assert lowering * basis == sp.zeros(5)
    left, middle, right = prepared.columnspace()
    modes = sp.Matrix.hstack(2 * left + middle, middle, 2 * right + middle)
    assert modes.T * modes == sp.diag(3, 1, 3)
    return lowering, basis, modes


def projectors(panel):
    assert panel["upper_pairs"] == NAMES
    projectors = {}
    for (i, j), destinations in zip(PAIRS, panel["transitions"], strict=True):
        swap = sp.zeros(10)
        for index, (a, b) in enumerate(PAIRS):
            exchange = {i: j, j: i}
            moved = tuple(sorted((exchange.get(a, a), exchange.get(b, b))))
            dest = NAMES.index(destinations[index])
            assert PAIRS[dest] == moved
            swap[dest, index] = 1
        assert swap.T == swap and swap * swap == sp.eye(10)
        projectors[i,j] = (sp.eye(10) - swap) / 2
    return projectors


def reachable(generator, launch):
    span = launch
    while True:
        growing = sp.Matrix.hstack(span, generator * span)
        expanded = sp.Matrix.hstack(*growing.columnspace())
        if expanded.cols == span.cols:
            return span.cols
        span = expanded


def energies(generator, lab):
    polynomial = generator.charpoly().as_poly().sqf_part()
    roots = polynomial.intervals(eps=sp.Rational(1, 10**12))
    assert len(roots) == polynomial.degree()
    intervals = [tuple(F(x) for x in pair) for pair, _ in roots]
    return {
        "distinct_lines": [bracket(pair) for pair in intervals],
        "increasing_affine": nearest(intervals, range(len(intervals)), lab),
        "reversed_affine": nearest(intervals, range(len(intervals)), lab, True),
    }


def compare(generator, lowering, basis, lab):
    rays = basis[:, :3]
    compressed = {}
    for size in [3, 5]:
        u = basis[:, :size]
        compressed[str(size)] = energies((u.T * u).inv() * u.T * generator * u, lab)
    return {
        "mean_above_common_exterior": [str((v.T * generator * v)[0]) for v in rays.columnspace()],
        "variance": [str((v.T * generator**2 * v)[0] - (v.T * generator * v)[0]**2)
                     for v in rays.columnspace()],
        "reachable_dimensions": [reachable(generator, ray) for ray in rays.columnspace()],
        "joint_reachable_dimension": reachable(generator, rays),
        "rank_outside_weak_doublets": (lowering * generator * basis).rank(),
        "all_lines": energies(generator, lab),
        "compressed_controls": compressed,
    }


def flux_theorem(lowering, basis):
    """All real link offsets. Certify the unique opening with three admissible directions."""
    offsets = sp.symbols("a:d")
    origin = [-sp.Rational(1, 2), -sp.Rational(1, 2), -sp.Rational(3, 2), -sp.Rational(3, 2)]
    flux = [[origin[k] + v + int(a <= k) + int(b <= k) for k, v in enumerate(offsets)]
            for a, b in PAIRS]
    electric = sp.diag(*(sum(f**2 for f in row) for row in flux))
    leakage = (lowering * electric * basis).applyfunc(sp.expand)
    triples = list(combinations(range(5), 3))
    minors = [sp.Poly(leakage.extract(i, j).det(), *offsets) for i, j in product(triples, repeat=2)]
    monomials = sorted({z for m in minors for z in m.monoms()})
    assert set(monomials) == {z for z in product(range(4), repeat=4) if 1 <= sum(z) <= 3}
    coefficients = sp.Matrix([[m.coeff_monomial(t) for m in minors] for t in monomials])
    pivots = coefficients.rref()[1]
    determinant = coefficients[:, pivots].det(method="domain-ge")
    assert len(pivots) == 34 and determinant != 0
    balanced = leakage.subs(dict.fromkeys(offsets, 0))
    assert balanced.rank() == 2 and balanced[:, :3] == sp.zeros(5,3)
    return {
        "reference_path_flux_in_whole_charges_before_adding_two_uppers": list(map(str, origin)),
        "leakage_matrix_times_four": [[str(x) for x in row] for row in leakage.tolist()],
        "cubic_minors": len(minors), "monomials_degrees_one_to_three": len(monomials),
        "zero_based_pivot_minor_indices": pivots, "basis_determinant": str(determinant),
        "balanced_leakage_rank": balanced.rank(),
    }


def impulse(odd, modes, gains, constraints):
    """Work change after independent plates at the five lower-stock locations."""
    coefficients = []
    for mode in modes.columnspace():
        norm = mode.dot(mode)
        row = []
        for i, j in PAIRS:
            swap = sp.eye(10) - 2 * odd[i, j]
            changed = swap - sp.diag(*swap.diagonal())
            row.append(mode.dot(changed * mode) / (2 * norm))
        coefficients.append(row)
    # Apply arbitrary phases independently. Only the two end contacts matter
    # in the central mode, even for non-neighbour interactions.
    assert coefficients[1] == [-sp.Rational(1, 2)] + [0] * 8 + [-sp.Rational(1, 2)]
    slopes = [sp.expand(sum(g * c * (j-i)**2 for g,c,(i,j) in zip(gains,row,PAIRS))
                        .subs(constraints)) for row in coefficients]
    connected = {"01", "03", "04", "13", "14", "23", "24"}
    actual = dict(zip(gains, [int(name in connected) for name in NAMES]))
    # Independent direct readout at a pi/2 phase gradient by summing all odd probabilities.
    phase = sp.diag(*(sp.I ** (10 - i - j) for i,j in PAIRS))
    active = [odd[p] for p,s in zip(PAIRS, NAMES) if s in connected]
    work = []
    for mode in modes.columnspace():
        kick = phase * mode
        response = sum(kick.dot(p*kick, hermitian=True) - mode.dot(p*mode) for p in active)
        work.append(sp.simplify(response / mode.dot(mode)))
    assert work == [sp.Rational(1,6), -sp.Rational(1,2), -sp.Rational(3,2)]
    return {
        "work_coefficients_of_one_minus_cosine_in_pair_order": [list(map(str,row)) for row in coefficients],
        "uniform_tilt_curvatures": list(map(str, slopes)),
        "example_pairs": sorted(connected),
        "example_curvatures": [str(x.subs(actual)) for x in slopes],
        "example_work_pi_over_two": list(map(str, work)),
    }


def joint_control(odd, modes, balanced):
    """A coherent flag on a product of two swaps is a different work comparison."""
    def swap(i, j):
        return sp.eye(10) - 2 * odd[i, j]
    first = swap(0, 3) * swap(1, 4)
    second = swap(0, 4) * swap(1, 3)
    operation = balanced + 4*(sp.eye(10)-first)/2 + (sp.eye(10)-second)/2
    x, y, z = modes.columnspace()
    states = sp.Matrix.hstack(y, x-z, x+z)
    rates = sp.diag(1, 5, 17) / 4
    assert operation * states == states * rates
    return {"pairs_under_one_flag": [["03","14"], ["04","13"]],
            "gains": [4,1], "work_above_exterior": list(map(str, rates.diagonal()))}


def preserving_generators(odd, modes, balanced):
    """Test every exchange weight, including nonlocal transpositions compiled on the path."""
    gram = modes.T * modes
    complement = sp.eye(10) - modes * gram.inv() * modes.T
    gains = sp.symbols("j:10")
    exchange = sum((g * odd[pair] for g, pair in zip(gains, PAIRS)), sp.zeros(10))
    constraints = sp.solve(list(complement * exchange * modes), gains)
    assert constraints == {gains[i]: gains[j] for i, j in [(1,4),(2,6),(3,6),(5,6),(7,8)]}
    assert balanced * modes == modes / 4
    assert odd[0,1] * modes == modes * sp.diag(0,1,1)
    assert odd[3,4] * modes == modes * sp.diag(1,1,0)
    spectrum = (gram.inv() * modes.T * exchange.subs(constraints) * modes).applyfunc(sp.expand)
    assert spectrum.is_diagonal()
    rates = list(spectrum.diagonal())
    assert all(sp.diff(3 * (sum(rates) - r) - 2 * r, g) >= 0 for r in rates for g in gains)
    # Independently project each unit-weight subset without using the solved conditions.
    actions = [odd[p] * modes for p in PAIRS]
    closed = []
    distinct = []
    for setting in product([0,1], repeat=10):
        applied = sum((x for x, on in zip(actions, setting) if on), sp.zeros(10,3))
        if complement * applied != sp.zeros(10,3):
            continue
        chosen = [s for s, on in zip(NAMES, setting) if on]
        closed.append(chosen)
        readings = gram.inv() * modes.T * applied + sp.eye(3) / 4
        assert readings.is_diagonal() and modes * readings == applied + balanced * modes
        ordered = sorted(set(readings.diagonal()))
        if len(ordered) == 3:
            assert 2 * ordered[1] == ordered[0] + ordered[2]
            distinct.append({"pairs": chosen, "energies_in_flag_order": list(map(str,readings.diagonal()))})
    assert len(closed) == 32 and len(distinct) == 4
    return {
        "odd_flags_01_34": [[0,1], [1,1], [1,0]],
        "pair_order": NAMES, "exchange_contributions": list(map(str,rates)),
        "unit_subsets": 2**len(PAIRS), "closed": len(closed), "three_distinct": distinct,
        "impulse": impulse(odd, modes, gains, constraints),
        "two_swaps_under_one_flag_control": joint_control(odd, modes, balanced),
    }


def measure(run, collider):
    wiring = survey(run)
    replay = subprocess.run(["node", str(HERE / "five_native.mjs"), str(collider)],
                            input=json.dumps(wiring), text=True, check=True, stdout=subprocess.PIPE)
    records = json.loads(replay.stdout)
    earlier = json.loads((archive.HERE / "readings.json").read_bytes())
    assert records["wasm_sha256"] == earlier["wasm_sha256"]
    assert records["reader_sha256"] == earlier["electric_reader_sha256"]
    lowering, basis, modes = doublets()
    odd = projectors(records["tree"])
    assert odd == projectors(records["balanced"])
    assert all(lowering * p * basis == sp.zeros(5) for p in odd.values())
    assert lowering.T * lowering == 8 * sp.eye(10) - 2 * sum(odd.values(), sp.zeros(10))
    exchange = sum((odd[i,i+1] for i in range(4)), sp.zeros(10))
    rays = basis[:, :3]
    electric = {}
    for name in ["tree", "balanced"]:
        panel = records[name]
        simulated = sp.Matrix([r["conditional_amplitudes_times_two"] for r in panel["launches"]]).T
        assert simulated == 2 * rays
        values = [sp.Rational(sum(f*f for f in row), SCALE) for row in panel["twice_path_flux"]]
        electric[name] = sp.diag(*values)
        del panel["transitions"]
    lab = gap_fraction([(m-e,m+e) for m,e in zip(MASSES, ERRORS, strict=True)])
    assert lab[0] < gap_fraction([(m,m) for m in MASSES])[0] < lab[1]
    releases = {
        "exchange_only": exchange, "tree_electric_only": electric["tree"],
        "tree_joint": exchange + electric["tree"],
        "balanced_joint": exchange + electric["balanced"],
    }
    readings = {name: compare(h, lowering, basis, lab) for name,h in releases.items()}
    assert readings["tree_joint"]["reachable_dimensions"] == [10,10,10]
    assert readings["tree_joint"]["rank_outside_weak_doublets"] == 5
    assert readings["exchange_only"]["joint_reachable_dimension"] == 5
    assert readings["balanced_joint"]["joint_reachable_dimension"] == 10
    return {
        "release": "20261203-electric-seams-v1", "run": run.name, "manifest_sha256": archive.MANIFEST,
        "path": PATH, "references": wiring["references"], "halo": wiring["halo"],
        "schedule": wiring["schedule"], "return_paths_for_shift": wiring["returns"],
        "field_unit": "sum E^2 / 36 in raw thirds, one c4 action per exchange action",
        "lab_gap_fraction": bracket(lab), "collider": records,
        "launch_gram": [[str(x) for x in row] for row in (rays.T * rays).tolist()],
        "opening_test": flux_theorem(lowering, basis),
        "invariance_test": preserving_generators(odd, modes, electric["balanced"]),
        "spectroscopy": readings,
    }


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("run", type=Path)
    cli.add_argument("collider", type=Path)
    args = cli.parse_args()
    print(json.dumps(measure(args.run, args.collider), indent=2))
