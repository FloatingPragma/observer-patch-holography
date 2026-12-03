"""Measure a global exchange line and then the original third receiver on matched birth pairs."""

import argparse
import hashlib
import json
import math
from pathlib import Path

from model.candidate_laws.reciprocal_seam_history.inputs import tile_bytes

import numpy as np
from scipy.linalg import eigh
import sympy as sp

from .family_access import HERE, RELEASE_SHA, check, star_edges

SHOTS = 262_144
ARMS = {"strict_singlet":-1, "end_recorded_mixture":0, "symmetric":1}
GATES = ("open", "shared_held", "spectator_held")
X = sp.Symbol("x")


def integer_spectrum(laplacian, endpoints):
    """Exact line multiplicities and dark lines for rational source and partner columns."""
    matrix = sp.Matrix(laplacian)
    factors = sp.factor_list(matrix.charpoly(X).as_expr(), X)[1]
    minimal = sp.prod(f for f,_ in factors)
    launch = sp.eye(48).extract(range(48), endpoints)
    powers = [launch]
    for _ in range(int(sp.degree(minimal, X))):
        powers.append(matrix*powers[-1])
    lines = []
    for polynomial, multiplicity in factors:
        complement = sp.Poly(sp.cancel(minimal/polynomial), X)
        seen = sp.zeros(48,2)
        for (power,), coefficient in complement.terms():
            seen += coefficient*powers[power]
        a,b = seen[:,0],seen[:,1]
        allowed = {"strict_singlet":a != b, "symmetric":a != -b, "end_recorded_mixture":a != sp.zeros(48,1) or b != sp.zeros(48,1)}
        # Every rational irreducible factor here is separable. Vanishing
        # of a rational launch residue is identical across conjugate roots.
        for (lo,hi), repeats in sp.Poly(polynomial,X).intervals(eps=sp.Rational(1,10**15)):
            check(repeats == 1, "Repeated root within an irreducible factor")
            lines.append((float((lo+hi)/4), int(multiplicity), str(polynomial), allowed))
    return sorted(lines, key=lambda row:row[0])


def component(seams, start):
    reached = {start}
    for _ in range(48):
        more = {a for a,b in seams if b in reached} | {b for a,b in seams if a in reached}
        if more <= reached:
            return reached
        reached |= more
    raise ValueError("Failed to traverse finite star")


def gate_read(case, source, partner, receiver, seams, gate):
    graph = np.zeros((48,48), dtype=np.int64)
    for a,b in seams:
        graph[a,a] += 1
        graph[b,b] += 1
        graph[a,b] -= 1
        graph[b,a] -= 1
    if gate == "shared_held":
        check(partner not in component(seams,source), "Held shared contact must disconnect forming owners")
    else:
        check(partner in component(seams,source), "Open forming contact failed")
    values, vectors = eigh(graph.astype(float)/2)
    roots = integer_spectrum(graph,(source,partner))
    lines = []
    for energy, multiplicity, factor, admissible in roots:
        eig = vectors[:,np.abs(values-energy)<1e-10]
        check(eig.shape[1] == multiplicity, "Numerical read missed an exact spectral projector")
        a,b = eig @ eig[source], eig @ eig[partner]
        ar = a[12*receiver:12*(receiver+1)]
        br = b[12*receiver:12*(receiver+1)]
        arms = {}
        for name, sign in ARMS.items():
            p = (a@a+b@b)/2 + sign*(a@b)
            joint = (ar@ar+br@br)/2 + sign*(ar@br)
            if not admissible[name]:
                check(abs(p) < 1e-12 and abs(joint) < 1e-12, "Nonzero read on an exact dark line")
                p, joint = 0.0, 0.0
            check(-1e-12 <= joint <= p+1e-12, "Joint event exceeds its energy line")
            arms[name] = {"line_probability":round(float(p),12),
                          "line_then_receiver_joint_probability":round(float(joint),12),
                          "receiver_given_line":round(float(joint/p),12) if p > 0 else None}
        lines.append({"exchange_energy":round(energy,9),"multiplicity":multiplicity,"factor_of_twice_energy":factor,
                      "exact_source_dark_arms":sorted(n for n,ok in admissible.items() if not ok),"arms":arms,
                      "strict_minus_recorded_joint_excess":round(float(-ar@br),12)})
    for name, sign in ARMS.items():
        categories = []
        for row in lines:
            arm = row["arms"][name]
            joint = arm["line_then_receiver_joint_probability"]
            categories += [joint, arm["line_probability"]-joint]
        categories = np.maximum(0,np.array(categories))
        check(abs(categories.sum()-1)<1e-10, "Line trials do not exhaust the preparation")
        seed = int.from_bytes(hashlib.sha256(f"{case['id']}/{gate}/{name}/tagged-lines-1".encode()).digest()[:8], "big")
        counts = np.random.default_rng(seed).multinomial(SHOTS,categories/categories.sum())
        for i,row in enumerate(lines):
            arm = row["arms"][name]
            arm["line_hits"] = int(counts[2*i]+counts[2*i+1])
            arm["line_then_receiver_hits"] = int(counts[2*i])
        mean = sum(r["exchange_energy"]*r["arms"][name]["line_probability"] for r in lines)
        expected = (graph[source,source]+graph[partner,partner]+2*sign*graph[source,partner])/4
        check(abs(mean-expected) < 1e-9, "Spectral mean disagrees with direct comparison")
    mean_energies = {name:float((graph[source,source]+graph[partner,partner]+2*s*graph[source,partner])/4) for name,s in ARMS.items()}
    strongest = max(lines,key=lambda row:row["strict_minus_recorded_joint_excess"])
    if gate == "shared_held":
        check(all(abs(row["strict_minus_recorded_joint_excess"]) < 1e-10 for row in lines),
              "Interference on disconnected shared contact")
    return {"arm_mean_exchange_energy":mean_energies,
            "strongest_positive_joint_excess_line":strongest["exchange_energy"] if strongest["strict_minus_recorded_joint_excess"] > 1e-10 else None,
            "lines":lines}


def run(tile):
    raw = tile_bytes(tile)
    check(hashlib.sha256(raw).hexdigest() == RELEASE_SHA, "Released four-observer chart changed")
    packet = json.loads(raw)
    cases = []
    for c in packet["cases"]:
        edges,out = star_edges(c,packet["internal"])
        receiver = next(i for i,cell in enumerate(c["cells"][:4]) if cell["offset"] == c["formation"]["receiver_offset"])
        partner_cell = c["partner_cell"]
        a,b = c["source"]["gateway"],12*partner_cell+c["partner"]["gateway"]
        spectator, = set((1,2,3)) - {receiver,partner_cell}
        spectator_seam, = [(p,12*j+q) for p,j,q in out if j == spectator]
        blocked = {"open":None, "shared_held":(a,b), "spectator_held":spectator_seam}
        read = {gate:gate_read(c,a,b,receiver,[s for s in edges if s != blocked[gate]],gate) for gate in GATES}
        open_line = next(x for x in read["open"]["lines"] if x["exchange_energy"] == read["open"]["strongest_positive_joint_excess_line"])
        open_factor = sp.Poly(sp.sympify(open_line["factor_of_twice_energy"]),X)
        held_factors = {x["factor_of_twice_energy"] for x in read["spectator_held"]["lines"]}
        survives = any(open_factor.gcd(sp.Poly(sp.sympify(f),X)).degree()>0 for f in held_factors)
        cases.append({"board":c["board"],"footprint":c["id"],"source":c["formation"]["source_offset"],
                      "partner":c["formation"]["partner_offset"],"third_receiver":c["formation"]["receiver_offset"],
                      "spectator":c["cells"][spectator]["offset"],
                      "open_strongest_line_exists_with_spectator_held":survives,"gates":read})
    observables = sum(len(gate["lines"])*2*len(ARMS) for case in cases for gate in case["gates"].values())
    halfwidth = math.sqrt(math.log(2*observables/.01)/(2*SHOTS))
    # The line and joint incidence counts are correlated within the same
    # acquisition. For either marginal the Hoeffding/union bound still holds.
    for case in cases:
        for gate in case["gates"].values():
            for row in gate["lines"]:
                for arm in row["arms"].values():
                    for counts,prob in [("line_hits","line_probability"),("line_then_receiver_hits","line_then_receiver_joint_probability")]:
                        check(abs(arm[counts]/SHOTS - arm[prob])<=halfwidth,"Count beyond joint diagnostic envelope")
    return {"construction":"Commissioned homogeneous one-stock exchange on the six released four-observer stars. The three source preparations occupy only the actual two facing birth ports. A complete ideal exchange-energy projection is followed by a sharp position measurement at the original third observer (all twelve ports).",
            "input_sha256":RELEASE_SHA,"shots_per_arm":SHOTS,"arm_count":len(cases)*len(GATES)*len(ARMS),
            "simultaneous_counting_error":{"probability_marginals":observables,
                "hoeffding_99_percent_absolute_halfwidth":halfwidth,
                "strict_minus_recorded_difference_halfwidth":2*halfwidth},
            "selection":"Within each gate choose the largest positive exact-model joint probability difference, strict singlet minus recorded end. Report every line and both conditional and unconditional readings. The counts use separate reproducible simulated trials.",
            "scope":"The line-first apparatus is a global projective device on a bounded commissioned exchange Hamiltonian. The historical third-station deliveries provide provenance and an address. They are separate from these new conditional receiver trials. An energy projection prepares a spectral component and may change its spatial distribution.",
            "cases":cases}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tile",type=Path,default=None, help="Optional original compact-cell table; defaults to the authenticated RER wiring")
    parser.add_argument("--verify",action="store_true")
    args = parser.parse_args()
    output = HERE/"tagged-lines.json"
    encoded = json.dumps(run(args.tile),indent=2,ensure_ascii=False)+"\n"
    if args.verify:
        check(encoded==output.read_text(),"Tagged line results differ")
        print("Verified joint line and receiver trials, exact dark lines and both held-contact controls on six stars.")
    else:
        output.write_text(encoded)
