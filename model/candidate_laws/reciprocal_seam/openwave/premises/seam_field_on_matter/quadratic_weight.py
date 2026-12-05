"""A quadratic word phase in the face step: what the recombined readings then depend on.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/quadratic_weight.py

Registered law used here: ElectricField (sharp seam and face values, registered face step) and swap_term (booked
full exchange) of model/candidate_laws/reciprocal_seam/electric.py. Declarations of this script, outside the
specification: the incident word (the lattice Coulomb word of declared reference charges and the mobile single),
the two alternatives, the calendar, and every word phase. A word phase multiplies the amplitude of a term by
exp(i g X) at each face step, with X one of the four quadratic forms below. It changes no sharp record. The
script tracks the exact exponent X of each alternative; a recombining reader whose two alternatives end on the
same unread words reads (1 + cos(g r))/2 for their relative exponent r.

Exponent per face step and unit coefficient g, word (E, B) before the step and (E', B') after it, in thirds of e:
  action     (h/2) (|E|^2 - |B|^2)      both values read before the step
  pr66       (h/2) (|E|^2 - |B'|^2)     the field part of the declared step Lagrangian of the temporal Maxwell
                                        action (Lean stepLagrangian: kinetic term at n, face term at n+1)
  electric   (h/2) |E|^2                h times the electric storage; 9 h times the work-meter budget
                                        sum(E^2)/18 of the Collider in bench units. With g < 0 this is the
                                        electric term exp(-i h H) of a lattice gauge theory in the electric basis
  budget     (h/2) (|E|^2 + B.B')       h times the row 26 field budget (conserved by the step)

Part A. Lattice Coulomb energy of two opposite unit charges on the cell against graph distance.
Part B. A mobile -e single and a declared reference charge at port s. Alternative 1 hops x0 -> x1 and waits n
        steps; alternative 0 waits at x0. The relative exponent r_n(s) of the two alternatives is compared, for
        every pair of reference positions, with n h (U(x1) - U(x0)), U the lattice Coulomb energy of the mobile
        charge in the word of the reference charge.
Part C. A face-free line: delayed crossing against a prompt one at each separation.
Part D. Design D2 of interference.py on the cell under the four word phases.
Writes quadratic-weight.json beside this file.
"""
import os
import sys
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

import sympy as sp  # noqa: E402

from model.candidate_laws.reciprocal_seam.electric import ElectricField, swap_term  # noqa: E402
from model.executable_model.carrier import CELL_SEAMS  # noqa: E402
from result_file import CARRIER, LAW, header, write  # noqa: E402

H = F(1, 3)
UP, DOWN = 4, 5
edges = tuple(CELL_SEAMS)
faces = [t for t in combinations(range(12), 3) if all(p in edges for p in combinations(t, 2))]
nb = {p: set() for p in range(12)}
for a, b in edges:
    nb[a].add(b)
    nb[b].add(a)


def distance(a, b):
    seen, frontier, d = {a}, {a}, 0
    while b not in seen:
        frontier = {q for p in frontier for q in nb[p]} - seen
        seen |= frontier
        d += 1
    return d


LAPLACE = sp.zeros(12)
for a, b in edges:
    LAPLACE[a, a] += 1
    LAPLACE[b, b] += 1
    LAPLACE[a, b] -= 1
    LAPLACE[b, a] -= 1
SOLVER = LAPLACE[:11, :11].inv()


def coulomb_potential(rho):
    """Exact phi with (outward divergence of the gradient word of phi) = rho on the cell, phi[11] = 0."""
    assert sum(rho) == 0
    phi = SOLVER * sp.Matrix(rho[:11])
    return [F(int(x.p), int(x.q)) for x in phi] + [F(0)]


def coulomb_word(rho):
    phi = coulomb_potential(rho)
    return {(a, b): phi[a] - phi[b] for a, b in edges}


def read(field):
    return (tuple(field.read(a, b) for a, b in edges), tuple(field._magnetic[f] for f in field._faces))


FORMS = {
    "action": lambda E, B, E2, B2: H / 2 * (sum(x * x for x in E) - sum(x * x for x in B)),
    "pr66": lambda E, B, E2, B2: H / 2 * (sum(x * x for x in E) - sum(x * x for x in B2)),
    "electric": lambda E, B, E2, B2: H / 2 * sum(x * x for x in E),
    "budget": lambda E, B, E2, B2: H / 2 * (sum(x * x for x in E) + sum(x * y for x, y in zip(B, B2))),
}
out = header([LAW, CARRIER])

# ---------------------------------------------------------------- Part A
energy, resistance = {}, {}
for a, b in combinations(range(12), 2):
    rho = [0] * 12
    rho[a], rho[b] = 1, -1
    word = coulomb_word(rho)
    phi = coulomb_potential(rho)
    f = ElectricField(edges, word, faces=faces)
    assert f.divergence() == {p: rho[p] for p in range(12)}
    before = read(f)
    f.step(H)
    assert read(f) == before, "the Coulomb word is not stationary under the registered face step"
    energy.setdefault(distance(a, b), set()).add(sum(v * v for v in word.values()) / 2)
    resistance[a, b] = resistance[b, a] = phi[a] - phi[b]
assert all(len(v) == 1 for v in energy.values())
R = {d: 2 * next(iter(v)) for d, v in energy.items()}
out["A_two_opposite_unit_charges_on_the_cell"] = {
    "half_sum_of_squared_seam_values_by_graph_distance": {str(d): str(next(iter(v))) for d, v in sorted(energy.items())},
    "effective_resistance_by_graph_distance": {str(d): str(R[d]) for d in sorted(R)},
    "the_coulomb_word_is_stationary_under_the_registered_face_step": True,
}

# ---------------------------------------------------------------- Part B
X0, X1, Q_MOBILE = 1, 7, -3
STEPS = 6


def exponents(rho):
    """Relative exponent (alternative 1 minus alternative 0) of every form after 1..STEPS waits."""
    word = coulomb_word(rho)
    arms = []
    for hop in (False, True):
        f = ElectricField(edges, word, faces=faces)
        if hop:
            term = swap_term(DOWN, UP, f.read(X0, X1))
            assert (term.left, term.right, term.amplitude, term.flux - term.prior_flux) == (UP, DOWN, 1, 3)
            f.apply_term(X0, X1, term)
        arms.append(f)
    totals = {name: F(0) for name in FORMS}
    table = {name: [] for name in FORMS}
    for _ in range(STEPS):
        befores = [read(f) for f in arms]
        for f in arms:
            f.step(H)
        afters = [read(f) for f in arms]
        for name, form in FORMS.items():
            totals[name] += form(*befores[1], *afters[1]) - form(*befores[0], *afters[0])
            table[name].append(totals[name])
    return table


part_b = {}
checks = 0
for charge, label, anchor in ((3, "opposite reference charge +e", None), (-3, "like reference charge -e", 11)):
    sources = [p for p in range(12) if p not in (X0, X1, anchor)]
    tables = {}
    for s in sources:
        rho = [0] * 12
        rho[X0] += Q_MOBILE
        rho[s] += charge
        if anchor is not None:                      # neutralising reference +2e at a fixed port
            rho[anchor] -= Q_MOBILE + charge
        tables[s] = exponents(rho)
    for s, t in combinations(sources, 2):
        psi = coulomb_potential([charge * ((p == s) - (p == t)) for p in range(12)])
        predicted = Q_MOBILE * (psi[X1] - psi[X0])           # [U(x1) - U(x0)] at s minus the same at t
        via_resistance = -F(Q_MOBILE * charge, 2) * ((resistance[X1, s] - resistance[X0, s])
                                                      - (resistance[X1, t] - resistance[X0, t]))
        assert predicted == via_resistance
        for name in FORMS:
            for n in range(1, STEPS + 1):
                assert tables[s][name][n - 1] - tables[t][name][n - 1] == n * H * predicted, (label, s, t, name, n)
                checks += 1
    rows = {}
    ref = sources[0]
    for s in sources:
        dU = -F(Q_MOBILE * charge, 2) * (resistance[X1, s] - resistance[X0, s])
        rows[f"reference at port {s}"] = {
            "graph distance to x0 and to x1": [distance(s, X0), distance(s, X1)],
            "U(x1) - U(x0) = -(q Q / 2) (R(x1, s) - R(x0, s))": str(dU),
            "exponent per step and unit g, h (U(x1) - U(x0))": str(H * dU),
            "r_n(s) - r_n(first row), action form, n = 1..6": [str(tables[s]["action"][n] - tables[ref]["action"][n]) for n in range(STEPS)],
        }
    part_b[label] = rows
out["B_mobile_single_and_reference_charge"] = {
    "hop": [X0, X1], "mobile_charge_thirds": Q_MOBILE,
    "identity": "r_n(s) - r_n(t) = n h ([U(x1) - U(x0)] at s - the same at t), all four forms, all pairs of reference positions, n = 1..6",
    "exact_comparisons": checks, **part_b,
}

# ---------------------------------------------------------------- Part C: a face-free line
line_edges = tuple((i, i + 1) for i in range(6))
line = {}
for x in (1, 2, 3, 4):
    word = {e: (3 if e[1] <= x else 0) for e in line_edges}        # reference +e at port 0, mobile -e at port x
    arms = []
    for delayed in (False, True):
        f = ElectricField(line_edges, word)
        assert f.divergence().get(0, 0) == 3 and f.divergence().get(x, 0) == -3
        total = F(0)
        for tick in range(2):
            if (tick == 0) != delayed:
                term = swap_term(DOWN, UP, f.read(x, x + 1))
                f.apply_term(x, x + 1, term)
            total += H / 2 * sum(f.read(*e) ** 2 for e in line_edges)
            f.step(H)
        arms.append((total, tuple(f.read(*e) for e in line_edges)))
    assert arms[0][1] == arms[1][1], "the two alternatives leave different words"
    rel = arms[1][0] - arms[0][0]
    line[f"mobile single at separation {x}, hop to {x + 1}"] = {
        "half sum of squared seam values at the two separations": [str(F(9 * x, 2)), str(F(9 * (x + 1), 2))],
        "delayed minus prompt exponent per unit g, electric form": str(rel),
        "equals minus h times the energy step": rel == -H * F(9, 2),
    }
out["C_face_free_line_opposite_charges"] = line

# ---------------------------------------------------------------- Part D: design D2 under the four forms
cycle = (0, 1, 7)


def d2_exponents(k):
    word = {e: F(0) for e in edges}
    word[(0, 5)] += -3
    word[(0, 1)] += 3
    for a, b in ((0, 1), (1, 7), (7, 0)):
        e = tuple(sorted((a, b)))
        word[e] += 3 * k if a < b else -3 * k
    base = ElectricField(edges, word, faces=faces)
    base.step(H)                                               # S waits one registered step
    arms = []
    for carried in (False, True):
        f = ElectricField(edges, {e: base.read(*e) for e in edges}, faces=faces)
        f._magnetic.update(base._magnetic)                     # a copy of the stepped word
        stocks = {p: UP for p in range(12)}
        stocks[1] = DOWN
        totals = {name: F(0) for name in FORMS}

        def wait():
            before = read(f)
            f.step(H)
            after = read(f)
            for name, form in FORMS.items():
                totals[name] += form(*before, *after)

        for x, y in ((1, 7), (7, 0), (0, 1)):
            wait()
            if carried:
                term = swap_term(stocks[x], stocks[y], f.read(x, y))
                f.apply_term(x, y, term)
                stocks[x], stocks[y] = term.left, term.right
        wait()
        assert stocks[1] == DOWN
        arms.append(totals)
    return {name: arms[1][name] - arms[0][name] for name in FORMS}, str(base._magnetic[cycle])


d2 = {"face value at the start of P": {}}
values = {}
for k in (1, 0, -1):
    values[k], d2["face value at the start of P"][str(k)] = d2_exponents(k)
for name in FORMS:
    rel = {k: values[k][name] for k in values}
    assert rel[1] - rel[0] == rel[0] - rel[-1]
    d2[name] = {"relative exponent forward, blank, reverse": [str(rel[1]), str(rel[0]), str(rel[-1])],
                "change per unit setting": str((rel[1] - rel[-1]) / 2), "as float": float((rel[1] - rel[-1]) / 2),
                "to two decimals": f"{float((rel[1] - rel[-1]) / 2):.2f}"}
out["D_design_D2_cell_under_four_word_phases"] = d2

print(write("quadratic-weight.json", out), end="")
