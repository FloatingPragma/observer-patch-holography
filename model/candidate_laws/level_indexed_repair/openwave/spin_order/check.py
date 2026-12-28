"""Check the half-turn pairs, balanced detector identity and a higher-spin control."""
from collections import defaultdict
from fractions import Fraction
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import runpy
import sys

from sympy import I, Matrix, Rational, diag, eye, simplify, symbols, zeros

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
ROOT = LAW.parents[2]
sys.path.insert(0, str(ROOT / "code/a5_closure"))
import coset_carrier_certificate as cover  # noqa: E402


def half_turns():
    archive = LAW / "experiments/particle_identification/matter/spin/turn_aperture/read.py"
    _, rotations, stars = runpy.run_path(str(archive))["group_and_stars"]()
    source = cover.build_source(cover.load_json(
        ROOT / "code/a5_closure/manifests/coset_carrier_reference.json"
    ))
    quotient, _ = cover.central_quotient(source)
    fixture = cover.load_fixture()
    assert fixture.port_action == rotations
    _, placements, _ = cover.presentation_placements(quotient)
    placement = min(placements, key=cover.placement_key)
    phi, _ = cover.relabel(quotient, placement, cover.build_incidence(quotient, placement), fixture)
    indices, reps = cover.coset_index(quotient, placement[0])
    lifts = defaultdict(list)
    for g in source.elements:
        perm = tuple(phi[indices[quotient.mul(quotient.canon(g), reps[phi.index(i)])]]
                     for i in range(12))
        lifts[perm].append(g)
    assert set(lifts) == rotations and all(len(v) == 2 for v in lifts.values())

    def compose(x, y):
        return tuple(x[i] for i in y)

    identity = tuple(range(12))
    halves = sorted(r for r in rotations if r != identity and compose(r, r) == identity)
    pairs = [(x, y) for x, y in combinations(halves, 2) if compose(x, y) == compose(y, x)]
    assert len(halves) == len(pairs) == 15
    for x, y in pairs:
        for a, b in product(lifts[x], lifts[y]):
            ab, ba = source.mul(a, b), source.mul(b, a)
            assert ab != ba and ab == source.mul(source.minus_identity, ba)
    def axes(r):
        return [(i, r[i]) for i in range(12) if i < r[i] and r[i] in stars[i]]
    x, y = pairs[0]
    assert axes(x) == [(0, 1), (10, 11)] and axes(y) == [(4, 6), (5, 7)]
    assert axes(compose(x, y)) == [(2, 8), (3, 9)]
    return len(pairs)


def detector():
    # Free noncommuting operators. This identity only needs P²=P; it is
    # independent of sector dimension, the action of B or an input vector.
    P, gate = symbols("P gate", commutative=False)
    involution = 2 * P - 1
    residual = (involution*gate + gate*involution)*P - 2*P*gate*P
    assert (residual - 2*gate*(P**2-P)).expand() == 0

    p, z, w, a, b = symbols("p z w a b")
    # In the first analyzer's basis, B = b(2P - I) with P a rank-one projector.
    # Its diagonal is p,1-p. The bright identity holds for all off-diagonal entries.
    A = a * diag(1, -1)
    B = b * Matrix([[2*p - 1, z], [w, 1 - 2*p]])
    bright = (A*B + B*A) / 2
    assert simplify(bright - a*b*(2*p - 1)*eye(2)) == zeros(2)
    assert simplify(bright.subs(p, Rational(1, 2))) == zeros(2)

    # Symmetric cube of the defining spinor, in the four ordered monomials
    # u³, u²v, uv², v³. The z-generator has four different projections.
    X = I * Matrix([[int(i+j == 3) for j in range(4)] for i in range(4)])
    twice_jz = [3, 1, -1, -3]
    Z = diag(*[(-I)**m for m in twice_jz])
    assert X*Z == -Z*X and X**2 == Z**2 == -eye(4)
    assert (X*Z + Z*X) / 2 == zeros(4)
    assert len(set(twice_jz)) == 4


def order_record_bound():
    experiment = LAW / "experiments/particle_identification/propagation/marker_gates"
    with gzip.open(experiment / "books.json.gz", "rt") as stream:
        books = json.load(stream)
    score = runpy.run_path(str(experiment / "check.py"))["score"](books)
    assert score["trials"] == 288 and score["inputsDistinguishingFinalOrder"] == 0
    marked = score["inputsDistinguishingFirstAction"]
    # Perfectly distinguishable order records leave no cross term in the
    # reduced two-arm output. The unmarked cases may have any phase.
    lower = Fraction(marked, 2 * 32)
    assert (lower, 1 - lower) == (Fraction(3, 8), Fraction(5, 8))
    return marked


if __name__ == "__main__":
    count = half_turns()
    detector()
    marked = order_record_bound()
    print(f"{count} commuting proper half-turn pairs, all {4*count} lift choices, "
          "the sector and two-level detector identities and the spin-3/2 control verified.")
    print(f"Observer 1943 distinguishes {marked}/32 matched orders. With that witness retained, "
          "a balanced comparison on the uniform menu has bright probability between 3/8 and 5/8.")
