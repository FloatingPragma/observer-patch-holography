"""Test forward charged echoes on the three joined faces of a Level 202 birth."""

import argparse
from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path

import sympy as sp

from ....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ...receipts import matches
from ...row_30.collective_response import geometry


HERE = Path(__file__).resolve().parent
WIRES = HERE.parents[1] / "row_30" / "collective-wiring.json"
RECEIPT = HERE / "multiface-echo.json"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def routed_edges(rim, start, move):
    """One signed travel on the ring, without a change of direction within a tick."""
    require(move in range(-2, 3), "Expected zero, one or two booked hops")
    direction = 1 if move > 0 else -1
    for _ in range(abs(move)):
        end = (start + direction) % len(rim)
        yield rim[start], rim[end]
        start = end


def unit_current(edges, rim, start, move):
    # Moving a lower weak stock across charge zero adds +3 on the outgoing seam.
    current = sp.zeros(len(edges), 1)
    for a, b in routed_edges(rim, start, move):
        current[edges.index(tuple(sorted((a, b))))] += 1 if a < b else -1
    return current


def first_move_certificate(edges, rim, boundary):
    """Certify a nonzero magnetic difference after every finite common-length suffix.

    With K = C.T*C and v the signed face sum of the differential routing
    current divided by 3, the native curl gives
    B[n] = (2I-K/9) B[n-1] - B[n-2] - v[n] for magnetic differences.
    Start at the first differing tick, after an arbitrary common prefix.
    B[1]=-v[1]. Thus 9**(n-1) B[n] is integral and equals
    (-K)**(n-1) (-v[1]) modulo 9. Every later integer drive drops out.
    Testing every residue orbit to its first repeat proves nonvanishing for
    all n. The finite orbits certify the congruence, not a physical period.
    """
    gram = boundary.T * boundary
    registered = sp.Matrix([[6, -1, 0], [-1, 6, -1], [0, -1, 6]])
    require(boundary.cols in (2, 3) and gram == registered[:boundary.cols, :boundary.cols],
            "The pulse transfer differs from the adjoining faces")
    impulses = set()
    comparisons = 0
    for start in range(len(rim)):
        projected = {u: boundary.T * unit_current(edges, rim, start, u) for u in range(-2, 3)}
        for u, w in permutations(projected, 2):
            v = projected[u] - projected[w]
            require(v[0] == u - w and all(x == 0 for x in v[2:]), "Incorrect face projection of a rim current")
            impulses.add(tuple(int(x) for x in -v))
            comparisons += 1
    witnesses = []
    for impulse in sorted(impulses):
        residues = set()
        word = tuple(x % 9 for x in impulse)
        while word not in residues:
            require(any(word), "A distinct first move lost its magnetic witness")
            residues.add(word)
            word = tuple(int(x % 9) for x in -gram * sp.Matrix(word))
        witnesses.append({"first_magnetic_difference": list(impulse),
                          "nonzero_residues_before_repeat": len(residues)})
    return {"ordered_first_move_cases": comparisons, "modulus": 9, "first_move_orbits": witnesses}


def controls(wire, edges, sites, divergence):
    source = wire["source"]
    a, b = source["a"], source["b"]
    require(source["rank"] == 49 and source["strict"] and source["outward"] == -3
            and tuple(r & 3 for r in source["receipts"]) == (0, 2), "Wrong registered birth")
    require(all((g["a"], g["b"]) == edge and g["rank"] is not None
                for g, edge in zip(wire["edges"], edges, strict=True)), "Unenrolled circuit edge")
    refs = json.loads(WIRES.with_name("collective-response.json").read_text())["calibrated_charge_reference_sites"]
    require(len(set(refs)) == 3 and set(refs) <= set(sites) - set(wire["faces"][0]),
            "Charge references must be held off the travel rim")
    stocks = dict.fromkeys(sites, 0)
    stocks[b] = 6
    for site in refs:
        stocks[site] = 1
    # Same curl-free prebirth charge reference as the collective-field comparison.
    charge = sp.Matrix([CHARGE_THIRDS[stocks[p]] for p in sites])
    d = divergence[:-1, :]
    electric = d.T * (d * d.T).inv() * charge[:-1, :]
    require(divergence * electric == charge, "The preparation has an unbalanced source")
    terms = [t for t in repair_terms(0, 6, electric[edges.index((a, b))])
             if t.flux - t.prior_flux == source["outward"]]
    require(sum(abs(t.amplitude)**2 for t in terms) == sp.Rational(1, 2)
            and all((t.left, t.right) == (5, 4) for t in terms), "Wrong sharp birth component")
    stocks[a], stocks[b] = 5, 4
    electric[edges.index((a, b))] = terms[0].flux
    neutral = dict.fromkeys(sites, 0)
    neutral[a] = 4
    return (stocks, electric), (neutral, sp.zeros(len(edges), 1))


def forward(moves, start, edges, faces, boundary, preparation):
    stocks, initial = preparation
    stocks = stocks.copy()
    state = ElectricField(edges, dict(zip(edges, initial, strict=True)), faces=faces)
    rim = faces[0]
    tag = stocks[rim[start]]
    require(all(state.enclosed([p]) == CHARGE_THIRDS[s] for p, s in stocks.items()), "Initial Gauss mismatch")
    # A seam belonging to just one active face reads that face's magnetic kick.
    taps = [next(i for i in range(len(edges)) if boundary[i, f] and sum(map(abs, boundary[i, :])) == 1)
            for f in range(len(faces))]
    magnetic = sp.zeros(len(faces), 1)
    previous = magnetic
    history = []
    for move in moves:
        prior = sp.Matrix([state.read(*e) for e in edges])
        for a, b in routed_edges(rim, start, move):
            require(stocks[a] == tag and CHARGE_THIRDS[stocks[b]] == 0, "Travel meets another charge")
            term = swap_term(stocks[a], stocks[b], state.read(a, b))
            state.apply_term(a, b, term)
            stocks[a], stocks[b] = term.left, term.right
        start = (start + move) % len(rim)
        routed = sp.Matrix([state.read(*e) for e in edges])
        state.step(Fraction(1, 3))
        electric = sp.Matrix([state.read(*e) for e in edges])
        observed = sp.Matrix([3 * (electric[i] - routed[i]) * boundary[i, f] for f, i in enumerate(taps)])
        require(electric - routed == boundary * observed / 3, "The edge reporters disagree")
        require(observed == magnetic - boundary.T * routed / 3, "The forward magnetic update differs")
        if history:
            predicted = (2 * sp.eye(len(faces)) - boundary.T * boundary / 9) * magnetic - previous
            require(observed == predicted - boundary.T * (routed - prior) / 3, "Wrong driven recurrence")
        previous, magnetic = magnetic, observed
        require(all(state.enclosed([p]) == CHARGE_THIRDS[s] for p, s in stocks.items()), "Travel violates Gauss")
        history.append((electric, magnetic))
    return stocks, history


def run():
    wire = json.loads(WIRES.read_text())
    edges, faces, sites, divergence, boundary = geometry(wire)
    charged, neutral = controls(wire, edges, sites, divergence)
    start = faces[0].index(wire["source"]["a"])
    schedules = json.loads((HERE / "charge-echo.json").read_text())
    records = []
    for key in ("fiveTickEcho", "forwardFieldClockMatchedExcursions"):
        moves = schedules[key]["motions"]
        row = {"calendars": moves}
        for name, preparation, face_count in (("single_face", charged, 1), ("two_faces", charged, 2),
                                              ("three_faces", charged, 3), ("neutral", neutral, 3)):
            outputs = [forward(m, start, edges, faces[:face_count], boundary[:, :face_count], preparation)
                       for m in moves]
            (stock_a, arm_a), (stock_b, arm_b) = outputs
            require(stock_a == stock_b == preparation[0], "The terminal matter words did not return")
            ea, ba = arm_a[-1]
            eb, bb = arm_b[-1]
            require((ea == eb and ba == bb) == (name in ("single_face", "neutral")),
                    "Unexpected terminal field overlap")
            if name in ("two_faces", "three_faces"):
                require(ba != bb, "The magnetic records have lost the itinerary")
            row[name] = {"different_electric_readings": sum(1 for x in ea - eb if x),
                         "terminal_magnetic_difference_thirds": list(map(str, ba - bb))}
        records.append(row)
    return {"run": wire["run"], "manifest_sha256": wire["manifestSHA256"],
            "birth_endpoints": [wire["source"]["a"], wire["source"]["b"]], "birth_rank": wire["source"]["rank"],
            "faces": faces, "face_gram": [[int(k) for k in row] for row in (boundary.T * boundary).tolist()],
            "calendars_from_rank20_echo_on_rank49_rim": records,
            "all_finite_durations": {str(n): first_move_certificate(edges, faces[0], boundary[:, :n])
                                     for n in (2, 3)}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = run()
    if args.verify:
        require(matches(RECEIPT, record), "Different forward echo readings")
        print("Verified the one-face echoes, three-face magnetic records and all first-move residue orbits.")
    else:
        print(json.dumps(record, indent=2))
