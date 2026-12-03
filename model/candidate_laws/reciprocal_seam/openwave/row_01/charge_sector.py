"""Follow the calibrated Gauss sector of one unit through native operations."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, pairwise, product
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP

from .closed_cut import native
from .closed_cut.read import DONOR, INSIDE, OUTSIDE, ROUTE, SHAPES, chart, edge, fieldput
from .regional_moments import calibrated_turns

OUT = Path(__file__).with_name("charge-sector.json")


def unit_label(stock):
    return int(stock in (DOUBLE, WEAK_DOWN))


def colour_label(stock):
    return int(CHARGE_THIRDS[stock] == 1)


def supported_moves():
    moves = Counter()
    for a, b in product(range(len(CHARGE_THIRDS)), repeat=2):
        for name, terms in (("primary", repair_terms(a, b, Fraction(1, 2))),
                            ("full_swap", (swap_term(a, b, Fraction(1, 2)),))):
            assert sum(abs(term.amplitude)**2 for term in terms) == 1
            for term in terms:
                if not term.amplitude:
                    continue
                x, y = term.left, term.right
                change = term.flux - term.prior_flux
                assert change == CHARGE_THIRDS[x] - CHARGE_THIRDS[a]
                assert -change == CHARGE_THIRDS[y] - CHARGE_THIRDS[b]
                assert unit_label(a) + unit_label(b) == unit_label(x) + unit_label(y)
                assert colour_label(a) + colour_label(b) == colour_label(x) + colour_label(y)
                if name == "primary":
                    assert change % 3 == 0
                moves[name] += 1
    return dict(moves)


def paired_heralds():
    """Exhaust the common native words with mobile coloured spectators."""
    first = (WEAK_DOWN, WEAK_UP, 1, DOUBLE, VACANT)
    second = (WEAK_UP, WEAK_DOWN, 1, DOUBLE, VACANT)
    pending = [(first, second)]
    seen = set(pending)
    branches = cuts = 0
    while pending:
        left, right = pending.pop()
        differences = [CHARGE_THIRDS[a] - CHARGE_THIRDS[b] for a, b in zip(left, right, strict=True)]
        assert sorted(differences) == [-3, 0, 0, 0, 3]
        sites = [i for i, value in enumerate(differences) if value != 3]
        # Assign every site other than the reference to neither cut, left,
        # or right. Flux differences equal these differences by Gauss.
        for assignment in product((0, 1, 2), repeat=len(sites)):
            a, b = [sum(differences[i] for i, owner in zip(sites, assignment, strict=True)
                        if owner == side) for side in (1, 2)]
            assert (a, b) in ((-3, 0), (0, -3), (0, 0))
            cuts += 1
        for a, b in combinations(range(len(left)), 2):
            for op in (repair_terms, lambda x, y: (swap_term(x, y),)):
                for u, v in zip(op(left[a], left[b]), op(right[a], right[b]), strict=True):
                    assert (u.amplitude, u.collar) == (v.amplitude, v.collar)
                    l_next, r_next = list(left), list(right)
                    l_next[a], l_next[b] = u.left, u.right
                    r_next[a], r_next[b] = v.left, v.right
                    pair = (tuple(l_next), tuple(r_next))
                    if pair not in seen:
                        seen.add(pair)
                        pending.append(pair)
                    branches += 1
    return {"reachable_paired_words": len(seen), "shared_operation_branches": branches,
            "disjoint_cut_comparisons": cuts}


def discrepancy(field, stocks):
    return {node: f - CHARGE_THIRDS[stocks.get(node, VACANT)]
            for node, f in field.divergence().items() if f != CHARGE_THIRDS[stocks.get(node, VACANT)]}


def cuts_read(field, regions):
    sums = []
    for region in regions:
        boundary = field.boundary(region)
        assert all(f == -field.read(b, a) for a, b, f in boundary)
        sums.append(sum(f for _, _, f in boundary))
    return sums


def replay(raw):
    _, _, charges = calibrated_turns()
    assert tuple(charges) == CHARGE_THIRDS
    _, compensators, loop = chart(raw)
    face = tuple(a for a, _ in loop)
    nodes = {int(a): [row[0] for row in data[-1]] for a, data in raw["native_rows"].items()}
    edges = sorted({edge(a, b) for a, adjacent in nodes.items() for b in adjacent})
    regions = (*SHAPES, frozenset((OUTSIDE, *nodes[OUTSIDE])))
    assert not regions[0] & regions[2]
    reference = {path[-1]: 1 for path in compensators}
    assert all(DONOR not in r and not r.intersection(reference) for r in regions)

    base = Counter()
    for path in compensators:
        for a, b in pairwise(path):
            fieldput(base, a, b, -1)
    field = ElectricField(edges, base, faces=(face,))
    prepared = base.copy()
    for a, b in loop:
        fieldput(prepared, a, b, Fraction(1, 2))
    active = ElectricField(edges, prepared, faces=(face,))
    assert field.divergence() == active.divergence()
    assert any(active.read(a, b).denominator == 2 for a, b in edges)
    stocks = dict.fromkeys(ROUTE, WEAK_UP) | reference
    stocks[DONOR], stocks[ROUTE[0]] = DOUBLE, VACANT
    rows = []

    def read(stop, expected=None):
        assert not discrepancy(active, stocks)
        assert sum(unit_label(s) for s in stocks.values()) == 1
        assert sum(colour_label(s) for s in stocks.values()) == len(reference)
        readings = cuts_read(active, regions)
        assert all(q.denominator == 1 for q in map(Fraction, readings))
        pair = (readings[0], readings[2])
        assert pair in ((-3, 0), (0, -3), (0, 0))
        if expected is not None:
            assert readings == expected
        rows.append({"appointment": stop, "cut_charges_thirds": [int(q) for q in readings],
                     "vertices_with_nonzero_gauss_mismatch": 0})

    read("before_birth", [0, 0, 0])
    term = next(w for w in repair_terms(DOUBLE, VACANT, active.read(DONOR, ROUTE[0]))
                if (w.left, w.right) == (WEAK_UP, WEAK_DOWN))
    active.apply_term(DONOR, ROUTE[0], term)
    stocks[DONOR], stocks[ROUTE[0]] = term.left, term.right
    read("charged_strict_birth")
    for a, b in pairwise(ROUTE):
        term = swap_term(stocks[a], stocks[b], active.read(a, b))
        active.apply_term(a, b, term)
        stocks[a], stocks[b] = term.left, term.right
        read(f"arrived_{b}", [-3, -3, 0] if b == INSIDE else [0, 0, -3] if b == OUTSIDE else None)
        active.step()
        read(f"face_step_at_{b}")

    # Supply the two half-flux readings on the identical chart at the
    # outside stop. Leave the material stock and its reference unchanged.
    altered = Counter({(a, b): active.read(a, b) for a, b in edges})
    for a, b in pairwise(ROUTE[ROUTE.index(INSIDE):]):
        fieldput(altered, a, b, Fraction(-3, 2))
    half = ElectricField(edges, altered, faces=(face,))
    residual = {INSIDE: Fraction(-3, 2), OUTSIDE: Fraction(3, 2)}
    half_rows = []
    for tick in range(5):
        assert discrepancy(half, stocks) == residual
        cut = cuts_read(half, regions)
        assert cut == [Fraction(-3, 2)] * 3
        half_rows.append({"face_updates": tick, "cut_charges_thirds": list(map(str, cut))})
        half.step()
    return {"supported_nonzero_operations": supported_moves(), "paired_heralds": paired_heralds(),
            "source": [DONOR, ROUTE[0]],
            "archived_material_sha256": raw["run_digest"], "region_order": [sorted(r) for r in regions],
            "initial_face_circulation_added_per_edge_thirds": "1/2",
            "balanced_history": rows, "half_pattern_local_gauss_mismatch_thirds": {
                str(k): str(v) for k, v in residual.items()},
            "half_pattern_history": half_rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--material", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert args.material or not args.write
    source = json.loads(native.OUT.read_text())["archive"]
    if args.material:
        assert native.archive(args.material) == source
    text = json.dumps(replay(source), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(text)
    else:
        assert OUT.read_text() == text
    print("Verified the invariant Gauss sector and one-unit Level 202 cut comparison.")
