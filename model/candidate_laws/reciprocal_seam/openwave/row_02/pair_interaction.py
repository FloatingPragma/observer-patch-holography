"""Resolve the mixed phase of two charge-balanced v3 births with three local meters."""

import argparse
from functools import cache
from hashlib import sha256
from itertools import product
import json

import sympy as sp
from tools import strict_json

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write
from ..row_04.exact_release import verify as verify_native
from .common_port import strict_components
from .herald import HERE, require


CORE_HASH = "84566dd88ef865138545aef059b21edd321a3e1560a148ca81bfe10868575e1a"
SIGNS = (-1, 0, 1)
PAULI = {"X": sp.Matrix([[0, 1], [1, 0]]), "Y": sp.Matrix([[0, -sp.I], [sp.I, 0]]),
         "Z": sp.diag(1, -1)}
# Within one birth the two logical words are upper/lower and lower/upper.
CODE = [1, 2]


def quiet_amplitudes():
    inputs = list(product(range(len(LOADS)), repeat=2))
    columns = [charged_write(*word) for word in inputs]
    labels = sorted(label for label in set().union(*columns) if abs(label[1]) < 2)
    write = sp.SparseMatrix(len(labels), len(inputs), {
        (i,j): column[label] for j, column in enumerate(columns)
        for i, label in enumerate(labels) if label in column})
    restored = write.H * write
    require(restored.is_diagonal(), "Contraction of native quiet services transfers stock")
    return dict(zip(inputs, restored.diagonal(), strict=True))


def sources():
    verify_native()  # All 49 write columns, both singlets and all nine physical meter effects.
    raw = (HERE / "core-bookings.json").read_bytes()
    require(sha256(raw).hexdigest() == CORE_HASH, "The selected Level 202 bookings differ")
    core = json.loads(raw)
    pairs = core["selected_pairs"]
    require(core["stations_in_both_supports"] == core["gateways_between_supports"] == 0,
            "The two assay neighbourhoods meet")
    quiet = quiet_amplitudes()
    states, accrued = [], []
    for pair in pairs:
        phase = [sp.S.One, sp.S.One]
        for end, contacts in enumerate(pair["later_contacts_by_endpoint"]):
            require(len(contacts) == 2 and all(r["decision"] == "quiet" and r["own_load"] == 1
                    and r["rank"] > pair["formation_rank"] for r in contacts), "Wrong release sequence")
            for record in contacts:
                # The peer can be entangled with another owner. Its sharp load is all we condition on.
                for bit in (0, 1):
                    code = (WEAK_UP, WEAK_DOWN)[bit ^ end]
                    peers = [j for j, q in enumerate(LOADS) if q == record["peer_load"]]
                    coefficients = {quiet[code, j] for j in peers} | {quiet[j, code] for j in peers}
                    require(len(coefficients) == 1, "Peer code or seam orientation changes the return")
                    phase[bit] *= coefficients.pop()
        loads = pair["formation_loads"]
        require(sorted(loads) == [0, 2], "Invalid strict formation")
        components = strict_components(*(DOUBLE if q == 2 else VACANT for q in loads))
        density = sum((v * v.H for v in components.values()), sp.zeros(4))
        reduced = density.extract(CODE, CODE)
        require(reduced.trace() == 1, "Birth left the anticorrelated weak subspace")
        states.append(reduced)
        accrued.append(phase)
    ordinary = [a*b for a,b in product(*accrued)]
    return sp.kronecker_product(*states), ordinary, [p["endpoints"] for p in pairs]


def effect(axis, sign):
    # verify_native binds these weak restrictions and the outside result to the seven-level effects.
    return (sp.eye(2) + sign * PAULI[axis])/2 if sign else sp.zeros(2)


@cache
def meters(read_pair, axis):
    rows = {}
    for x, y, z in product(SIGNS, repeat=3):
        on_pair = sp.kronecker_product(effect(axis, x), effect("X", y)).extract(CODE, CODE)
        # The unmeasured endpoint on the other birth is traced out.
        tag = sp.kronecker_product(sp.eye(2), effect("Z", z)).extract(CODE, CODE)
        rows[x, y, z] = (sp.kronecker_product(on_pair, tag) if read_pair == 0
                         else sp.kronecker_product(tag, on_pair))
    require(sum(rows.values(), sp.zeros(4)) == sp.eye(4), "Incomplete meter on the logical code")
    return rows


def observe(density, read_pair):
    panels = {}
    fringes = [0, 0]
    for axis in ("X", "Y"):
        clicks = {key: (density * op).trace() for key, op in meters(read_pair, axis).items()}
        require(sum(clicks.values()) == 1 and all(p >= 0 for p in clicks.values()), "Invalid click law")
        for bit, z in enumerate((-1, 1)):
            cohort = {k: p for k, p in clicks.items() if k[2] == z}
            weight = sum(cohort.values())
            require(weight == sp.S.Half, "Missing conditioning cohort")
            corr = -sum(x*y*p for (x,y,_), p in cohort.items()) / weight
            for (x, y, _), probability in cohort.items():
                predicted = (1-x*y*corr)/8 if x and y else 0
                require(probability == predicted, "Conditional fringe fails a labelled outcome")
            fringes[bit] += corr if axis == "X" else sp.I*corr
        require(all(p == 0 for (x,y,z), p in clicks.items() if z == 0),
                "The opposite birth gave an outside-weak result")
        panels[axis] = clicks
    return fringes, panels


def compare(phases, density):
    """Each tuple supplies one equiprobable diagonal unitary on the four logical words."""
    operators = [sp.diag(*row) for row in phases]
    require(all(op.shape == (4, 4) and op.H * op == sp.eye(4) for op in operators),
            "A comparison phase law fails unitarity")

    def channel(state):
        return sum((op * state * op.H for op in operators), sp.zeros(4))/len(operators)

    # On fresh copies, a Z herald at each partner prepares one of four sharp words.
    for k in range(4):
        basis = sp.eye(4)[:, k]
        prob = density[k, k]
        require(prob == sp.Rational(1, 4), "Changed sharp-word preparation probability")
        require(channel(basis*basis.H) == basis*basis.H, "Sharp-word return failed")
    output = channel(density)
    return [observe(output, side) for side in range(2)]


def run(full=False):
    density, ordinary, addresses = sources()
    identity = (1, 1, 1, 1)
    local = (1, -1, sp.I, -sp.I)
    half_turn = (1, 1, 1, -1)
    laws = {"ordinary": [ordinary], "one_body_phases": [local],
            "joint_quarter_turn": [(1, 1, 1, sp.I)], "joint_half_turn": [half_turn],
            "unread_fair_joint_phase": [identity, half_turn]}
    expected = {"ordinary": [[1, 1], [1, 1]], "one_body_phases": [[sp.I, sp.I], [-1, -1]],
                "joint_quarter_turn": [[1, sp.I], [1, sp.I]],
                "joint_half_turn": [[1, -1], [1, -1]], "unread_fair_joint_phase": [[1, 0], [1, 0]]}
    out = {}
    event = {}
    for law, phases in laws.items():
        sides = compare(phases, density)
        fringes = [f for f, _ in sides]
        require(fringes == expected[law], "Signed phase or contrast differs: " + law)
        event[law] = sum(p for (x,y,z), p in sides[0][1]["X"].items() if z == 1 and x*y == 1)
        out[law] = {"conditional_fringes": [[str(v) for v in f] for f in fringes],
                    "upper_tag_and_equal_X_signs": str(event[law])}
        if full:
            out[law]["outcome_probabilities"] = [
                {axis: [str(clicks[key]) for key in product(SIGNS, repeat=3)]
                 for axis, clicks in panels.items()} for _, panels in sides]
    require(event["ordinary"] == 0 and event["joint_half_turn"] == sp.S.Half,
            "Full-record decision event differs")
    missed = (1-event["joint_half_turn"])**7
    require(missed < sp.Rational(1,100) <= (1-event["joint_half_turn"])**6,
            "Seven-release decision bound differs")
    # A proposed environment Gram matrix with two perfect edges and a hidden third
    # phase has negative determinant unless the third edge is also one.
    u, v = sp.symbols("u v", real=True)
    gram = sp.Matrix([[1, 1, u+sp.I*v], [1, 1, 1], [u-sp.I*v, 1, 1]])
    require(sp.expand(gram.det() + (1-u)**2 + v**2) == 0, "Hidden coherence test differs")
    return {"core_bookings_sha256": CORE_HASH, "addresses_candidate_and_partner": addresses,
            "sharp_word_preparation_probability": "1/4", "sharp_word_return_probability": "1",
            "side_order": "read first birth then second, each on fresh copies",
            "fringe_order": "other partner reads Z minus then plus",
            "outcome_order": "lexicographic (-1,0,+1) at active endpoint, active partner, other partner",
            "controls_and_native": out, "seven_independent_half_turn_misses": str(missed)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--outcomes", action="store_true", help="Print all 27 probabilities per setting")
    mode.add_argument("--verify", action="store_true", help="Compare the exact results with the receipt")
    args = cli.parse_args()
    result = run(args.outcomes)
    if args.verify:
        require(strict_json.matches(HERE / "pair-interaction.json", result),
                "Two-formation phase receipt differs")
        print("Verified both conditioning directions, all phase controls and the seven-release test.")
    else:
        print(json.dumps(result, indent=2))
