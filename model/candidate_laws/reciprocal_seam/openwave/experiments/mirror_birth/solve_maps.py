"""Exact step of the mirror comparison (row 25): which maps on the code take every operation to its reflected copy.

From the RER root (about two minutes):

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/mirror_birth/solve_maps.py

For each of the 120 relabellings g of the twelve ports (registered seam-graph automorphisms) the script solves,
in exact arithmetic,
    linear      X H_p       = H_g(p) X     for all ports p      (candidates for a unitary map)
    antilinear  X conj(H_p) = H_g(p) X     for all ports p      (candidates X K for an antiunitary map)
on the five-level code, first for the port generators alone, then with the code charge reader, then for the
finite turns at the contact angle, and checks the registered strict write, booked exchange and face step with
their induced maps on collar, flux and face records. The solution spaces are diagnostics of the computation: they
say which reflections of the port labels can be compared in full, and they are no reading of an observer.
Writes solve-maps.json beside this file.

Parts
  A  port generators H_p = P_p - Q_p alone (the step of the row solution, link 4), all 120 maps
  B  generators and the code charge reader (CHARGE_THIRDS), all 120 maps
  C  explicit code maps where a solution space is not empty, verified against the literal projectors
  D  registered repair_terms and swap_term on two owners and one seam with every candidate induced map
  E  finite turns pulse(p, pi/6) and pulse(p, pi) taken to the turn of the same exposure at g(p), direct solve
     in Q(s, sqrt3, i); outcome_law.py checks the turn of the opposite exposure
  F  registered face step on the registered one-cell chart (two owners and one seam hold no face)
  G  mouth ports of the registered strict births (Level 1 and Level 2 archives): which reflection fixes a seam
"""
import sys

sys.dont_write_bytecode = True
import random
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402
from common import (CHARGE_THIRDS, HALF_TURN_Z, INVERSION, MIRROR_X, MIRROR_Y, PORT_MAPS, S5,  # noqa: E402
                    V_SYM, W_SYM, repair_terms, swap_term)

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from sympy.polys.matrices import DomainMatrix  # noqa: E402

from model.experiments.joined_seam.current_epoch import PAULI, exact  # noqa: E402
from model.candidate_laws.reciprocal_seam.engine import native_inputs  # noqa: E402

PHI = (1 + S5) / 2
NV = sp.expand(V_SYM[:, 0].dot(V_SYM[:, 0]))               # |v|^2 = (5 + sqrt5)/2
QC = sp.diag(*CHARGE_THIRDS[1:6])                          # code charge reader in thirds of e
ARCHIVES = {1: "model/candidate_laws/reciprocal_seam/runs/level1-seed2026120113.npz",
            2: "model/candidate_laws/reciprocal_seam/runs/level2-seed2026120113.npz"}
CELL_CHART = "model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/alternatives.py"


def cross(u):
    x, y, z = u
    return sp.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def rational_pair(p):
    """A_p = H_p + H_q and B_p = |v| (H_p - H_q) for the antipode q of p, both with entries in Q(sqrt5, i).
    H_p = (A_p + B_p/|v|)/2 and H_q = (A_p - B_p/|v|)/2, and every relabelling sends antipodes to antipodes, so
    {X H_p = H_g(p) X for all p} and {X A_p = A_g(p) X, X B_p = B_g(p) X for all p} are the same system; its
    rank over Q(sqrt5, i) is its rank over every larger field."""
    v, w = V_SYM[:, p], W_SYM[:, p]
    A = sp.diag((sp.eye(3) - v * v.T / NV).applyfunc(sp.radsimp), -sp.eye(2))
    ws = sum((c * m for c, m in zip(w, PAULI)), sp.zeros(2))
    B = sp.diag(-sp.I * cross(v), -PHI * ws)
    return A.applyfunc(sp.expand), B.applyfunc(sp.expand)


PAIRS = [rational_pair(p) for p in range(12)]
PAIRS_CONJ = [(a.conjugate(), b.conjugate()) for a, b in PAIRS]


def rows_for(L, R):
    """Coefficient rows of X L - R X = 0 on the row-major entries of the 5 x 5 unknown X."""
    return sp.kronecker_product(sp.eye(5), L.T) - sp.kronecker_product(R, sp.eye(5))


def solution_space(g, antilinear, with_charge=False):
    source = PAIRS_CONJ if antilinear else PAIRS
    blocks = [rows_for(L, R) for p in range(12) for L, R in zip(source[p], PAIRS[g[p]])]
    if with_charge:
        blocks.append(rows_for(QC, QC))
    system = exact(sp.Matrix.vstack(*blocks))
    basis = system.nullspace().to_Matrix()
    assert basis.rows == 25 - system.rank()
    return [sp.Matrix(5, 5, list(basis.row(k))).applyfunc(sp.radsimp).applyfunc(sp.expand)
            for k in range(basis.rows)]


def float_nullity(H, g, antilinear, with_charge=False):
    """Second count on the literal float generators of the make_tables replica, by singular values."""
    eye = np.eye(5)
    blocks = [np.kron(eye, (H[p].conj() if antilinear else H[p]).T) - np.kron(H[g[p]], eye) for p in range(12)]
    if with_charge:
        q = np.diag(np.array(CHARGE_THIRDS[1:6], float))
        blocks.append(np.kron(eye, q) - np.kron(q, eye))
    return int((np.linalg.svd(np.vstack(blocks), compute_uv=False) < 1e-9).sum())


# ------------------------------------------------------------------ parts A, B, C

def parts_abc():
    real, other, H, _ = C.float_replica()
    length_v = float(sp.sqrt(NV))
    for p in range(12):                                      # the rational pairs are the stated combinations
        A = np.array(PAIRS[p][0].evalf(), complex)
        B = np.array(PAIRS[p][1].evalf(), complex)
        q = C.OPPOSITE[p]
        assert np.max(abs(A - (H[p] + H[q]))) < 1e-12 and np.max(abs(B - length_v * (H[p] - H[q]))) < 1e-12
        assert PAIRS[q][0] == PAIRS[p][0] and (PAIRS[q][1] + PAIRS[p][1]).applyfunc(sp.expand) == sp.zeros(5)
    table, solutions = [], {}
    for g in PORT_MAPS:
        S, Sc, det = C.frame_matrix(g)
        z_image = [sp.expand(x) for x in Sc[:, 2]]
        row = {"map": list(g), "det": det, "fixed_ports": C.fixed_ports(g),
               "image_of_electric_axis": [str(x) for x in z_image]}
        for label, charge in (("generators", False), ("generators_and_charge_reader", True)):
            entry = {}
            for antilinear in (False, True):
                basis = solution_space(g, antilinear, charge)
                assert len(basis) == float_nullity(H, g, antilinear, charge)
                invertible = has_invertible(basis)
                if len(basis) == 1:      # a lone solution is the colour block: it vanishes on the two weak levels
                    X = basis[0]
                    assert charge and X[3:, :] == sp.zeros(2, 5) and X[:, 3:] == sp.zeros(5, 2) and not invertible
                kind = "antilinear" if antilinear else "linear"
                entry[kind + "_solution_dim"] = len(basis)
                entry[("antiunitary" if antilinear else "unitary") + "_map_exists"] = invertible
                if charge and invertible:
                    solutions[g] = (antilinear, basis)
            row[label] = entry
        table.append(row)
    return table, solutions


def has_invertible(basis):
    """Whether the solution space holds an invertible X. If X intertwines two families of Hermitian generators,
    X^dagger X commutes with the first family, so the unitary factor of an invertible X intertwines as well:
    an invertible solution exists exactly when a unitary (for antilinear X K: an antiunitary) map exists."""
    if not basis:
        return False
    ks = sp.symbols(f"k0:{len(basis)}")
    X = sum((k * N for k, N in zip(ks, basis)), sp.zeros(5))
    blocks_ok = X[:3, 3:] == sp.zeros(3, 2) and X[3:, :3] == sp.zeros(2, 3)
    det = sp.expand(X[:3, :3].det() * X[3:, 3:].det()) if blocks_ok else sp.expand(X.det())
    return det != 0


def unitary_representative(basis):
    """Split a two-dimensional solution space into its colour and weak parts and scale each to a unitary."""
    assert len(basis) == 2
    for X in basis:
        assert X[:3, 3:] == sp.zeros(3, 2) and X[3:, :3] == sp.zeros(2, 3)
    colour = next(X[:3, :3] for X in basis if X[:3, :3] != sp.zeros(3))
    weak = next(X[3:, 3:] for X in basis if X[3:, 3:] != sp.zeros(2))

    def scaled(m):
        """Divide by the first nonzero entry, then by the norm of a column: a unitary with a real pivot."""
        pivot = next(x for x in m if x != 0)
        m = (m / pivot).applyfunc(sp.radsimp).applyfunc(sp.expand)
        norm2 = sp.simplify((m.H * m)[0, 0])
        m = (m / sp.sqrt(norm2)).applyfunc(sp.simplify)
        assert (m * m.H).applyfunc(sp.simplify) == sp.eye(m.rows)
        return m
    colour, weak = scaled(colour), scaled(weak)
    for X in basis:                      # the space is {c1 colour (+) c2 weak}
        for part, ref in ((X[:3, :3], colour), (X[3:, 3:], weak)):
            ratio = next((a / b for a, b in zip(part, ref) if b != 0), 0)
            assert (part - ratio * ref).applyfunc(sp.simplify) == sp.zeros(*part.shape)
    return colour, weak


def verify_literal(g, antilinear, colour, weak):
    """X H_p (or X conj(H_p)) = H_g(p) X with the literal exact projectors of common.py, and the charge reader."""
    X = C.block(C.mat(colour.tolist()), C.mat(weak.tolist()))
    q = C.mat(QC.tolist())
    for p in range(12):
        Hp = C.generator(p)
        if not C.meq(C.mm(X, C.mconj(Hp) if antilinear else Hp), C.mm(C.generator(g[p]), X)):
            return False
    return C.meq(C.mm(X, q), C.mm(q, X))


# ------------------------------------------------------------------ part D: write and exchange on two owners

C1, C2 = sp.symbols("c1 c2")                 # free unit phases of the colour and the weak block


def conj_coeff(x):
    """Conjugate of a coefficient built from rationals, i and the unit phases c1, c2."""
    return sp.sympify(x).xreplace({C1: 1 / C1, C2: 1 / C2}).xreplace({sp.I: -sp.I})


def alphabet_map(colour, weak):
    """The code map c1 colour (+) c2 weak with its induced action on the vacancy (fixed) and on the double (the
    determinant of the weak block, CURRENT_EPOCH.md: "the double receives the determinant of the weak block")."""
    M = sp.zeros(7)
    M[0, 0] = 1
    M[1:4, 1:4] = C1 * colour
    M[4:6, 4:6] = C2 * weak
    M[6, 6] = sp.simplify((C2 * weak).det())
    return M


def apply_map(state, M, antilinear, coin, dsign, eps, exchange, eta):
    out = {}
    for (l, r, collar, flux), amp in state.items():
        amp = conj_coeff(amp) if antilinear else amp
        new_collar = None if collar is None else ((1 - collar[0]) if coin else collar[0], dsign * collar[1])
        if collar is not None:
            amp = amp * eta
        for l2 in range(7):
            for r2 in range(7):
                weight = M[l2, l] * M[r2, r]
                if weight != 0:
                    key = (r2, l2, new_collar, eps * flux) if exchange else (l2, r2, new_collar, eps * flux)
                    out[key] = out.get(key, 0) + amp * weight
    return {k: sp.simplify(v) for k, v in out.items() if sp.simplify(v) != 0}


def write_op(state):
    out = {}
    for (l, r, collar, flux), amp in state.items():
        assert collar is None                                   # the work seam is blank
        for t in repair_terms(l, r, flux):                      # registered strict or quiet repair
            key = (t.left, t.right, t.collar, t.flux)
            out[key] = out.get(key, 0) + amp * t.amplitude
    return out


def swap_op(state):
    out = {}
    for (l, r, collar, flux), amp in state.items():
        t = swap_term(l, r, flux)                               # registered booked full exchange
        key = (t.left, t.right, collar, t.flux)
        out[key] = out.get(key, 0) + amp * t.amplitude
    return out


def same(a, b):
    return set(a) == set(b) and all(sp.simplify(a[k] - b[k]) == 0 for k in a)


def part_d(code_maps):
    results = []
    fluxes = (0, 3, -3, 17)
    for name, (antilinear, colour, weak) in code_maps.items():
        M = alphabet_map(colour, weak)
        passing = []
        for exchange in (False, True):
            for coin in (False, True):
                for dsign in (1, -1):
                    for eps in (1, -1):
                        for eta in (1, -1):
                            args = (M, antilinear, coin, dsign, eps, exchange, eta)
                            ok = True
                            for l in range(7):
                                for r in range(7):
                                    for x in fluxes:
                                        start = {(l, r, None, x): sp.Integer(1)}
                                        if not same(apply_map(write_op(start), *args),
                                                    write_op(apply_map(start, *args))):
                                            ok = False
                                        born = write_op(start)
                                        if not same(apply_map(swap_op(born), *args),
                                                    swap_op(apply_map(born, *args))):
                                            ok = False
                                    if not ok:
                                        break
                                if not ok:
                                    break
                            if ok:
                                passing.append([exchange, coin, dsign, eps, eta])
        results.append({"code_map": name, "antiunitary": antilinear, "free_unit_phases": ["c1 (colour)", "c2 (weak)"],
                        "induced_on_vacancy": "1", "induced_on_double": str(M[6, 6]),
                        "candidates_tested": 32, "label_pairs": 49, "incident_fluxes": list(fluxes),
                        "induced_maps_that_intertwine_write_and_exchange": {
                            "columns": ["owners exchanged", "coin flipped", "contrast sign", "flux sign",
                                        "sign on the written collar"], "rows": passing}})
    return results


# ------------------------------------------------------------------ part E: finite turns

NAMED = (("identity", tuple(range(12))), ("half turn about the electric axis", HALF_TURN_Z),
         ("mirror x", MIRROR_X), ("mirror y", MIRROR_Y), ("port inversion", INVERSION))


def part_e(maps=NAMED, angles=("pi/6", "pi")):
    """Direct solve of X pulse(p, t) = pulse(g(p), t) X (linear) and X conj(pulse(p, t)) = pulse(g(p), t) X
    (antilinear) in Q(s, sqrt3, i): first on ports 0, 1, 5, then the part that solves the other nine ports.
    Both systems ask for the turn of the same exposure t at the relabelled port."""
    K = sp.QQ.algebraic_field(C.S_EXPR, sp.sqrt(3), sp.I)
    theta_k, i_k = K.from_sympy(C.KR.ext.as_expr()), K.from_sympy(sp.I)

    def to_k(a):                                               # K_R -> K by Horner at the primitive element
        acc = K.zero
        for c in a.to_list():
            acc = acc * theta_k + K.convert(c)
        return acc

    def k_matrix(m, conj=False):
        return [[to_k(x.re) + (-1 if conj else 1) * i_k * to_k(x.im) for x in row] for row in m]

    def rows(L, R):                                            # X L - R X on the row-major entries of X
        out = []
        for i in range(5):
            for j in range(5):
                row = [K.zero] * 25
                for k in range(5):
                    row[5 * i + k] = row[5 * i + k] + L[k][j]
                    row[5 * k + j] = row[5 * k + j] - R[i][k]
                out.append(row)
        return out

    out = []
    for angle in angles:
        turns = [C.block(*C.pulse(p, angle)) for p in range(12)]
        plain = [k_matrix(u) for u in turns]
        conj = [k_matrix(u, True) for u in turns]
        for name, g in maps:
            dims = []
            for antilinear in (False, True):
                source = conj if antilinear else plain
                system = [r for p in (0, 1, 5) for r in rows(source[p], plain[g[p]])]
                basis = DomainMatrix(system, (len(system), 25), K).nullspace()
                vectors = [basis.rep.to_ddm()[k] for k in range(basis.shape[0])]
                if vectors:                                    # keep the part that also solves the other ports
                    rest = [r for p in range(12) if p not in (0, 1, 5) for r in rows(source[p], plain[g[p]])]
                    residual = [[sum((r[c] * vec[c] for c in range(25)), K.zero) for vec in vectors] for r in rest]
                    rank = DomainMatrix(residual, (len(residual), len(vectors)), K).rank()
                    dims.append(len(vectors) - rank)
                else:
                    dims.append(0)
            out.append({"dwell": angle, "map": name, "linear_solution_dim": dims[0],
                        "antilinear_solution_dim": dims[1]})
    return out


# ------------------------------------------------------------------ part F: face step

def part_f():
    sys.path.insert(0, str(C.ROOT / Path(CELL_CHART).parent))
    from alternatives import cell_chart, word  # record seam_field_on_matter: registered cell seams, 20 faces
    chart = cell_chart()
    rng = random.Random(20261206)
    outward = {}
    for face in chart.faces:                                   # +1 if the stored order is outward-oriented
        det = sp.expand(sp.Matrix.hstack(*(V_SYM[:, p] for p in face)).det())
        outward[face] = 1 if det > 0 else -1

    def random_field():
        f = chart.field({e: Fraction(rng.randint(-9, 9), rng.randint(1, 4)) for e in chart.edges})
        for face in chart.faces:
            f._magnetic[face] = Fraction(rng.randint(-9, 9), rng.randint(1, 4))
        return f

    def relabel(field, g, rule):
        new = chart.field()
        for a, b in chart.edges:
            new._put(g[a], g[b], field.read(a, b))
        for face in chart.faces:
            image = tuple(sorted(g[p] for p in face))
            if rule == "oriented":       # the stored value follows the stored order of the image face
                perm = [image.index(g[p]) for p in face]
                parity = sum(1 for i in range(3) for j in range(i) if perm[j] > perm[i]) % 2
                sign = -1 if parity else 1
            else:                        # outward-oriented value carried with a fixed factor
                sign = outward[face] * outward[image] * (1 if rule == "outward_kept" else -1)
            new._magnetic[image] = sign * field._magnetic[face]
        return new

    counts = {rule: {"proper_commute": 0, "improper_commute": 0}
              for rule in ("oriented", "outward_kept", "outward_negated")}
    fields = [random_field() for _ in range(3)]
    for g in PORT_MAPS:
        det = C.frame_matrix(g)[2]
        for rule in counts:
            ok = True
            for f in fields:
                one = relabel(f, g, rule)
                one.step(Fraction(1, 3))                        # registered source-free face step
                stepped = chart.field({e: f.read(*e) for e in chart.edges})
                stepped._magnetic = dict(f._magnetic)
                stepped.step(Fraction(1, 3))
                two = relabel(stepped, g, rule)
                ok = ok and word(chart, one) == word(chart, two)
            counts[rule]["proper_commute" if det == 1 else "improper_commute"] += ok
    return {"chart": "registered one-cell chart: 30 seams, 20 faces", "step": "1/3", "random_rational_words": 3,
            "generator_seed_of_the_words": 20261206,
            "relabellings_that_commute_with_the_registered_step": counts}


# ------------------------------------------------------------------ part G: mouths of registered strict births

def part_g(table):
    admits = {tuple(r["map"]) for r in table if r["det"] == -1
              and r["generators_and_charge_reader"]["antiunitary_map_exists"]}
    mirrors = [tuple(r["map"]) for r in table if r["det"] == -1 and len(r["fixed_ports"]) == 4]
    by_port = {p: [list(g) for g in mirrors if g[p] == p] for p in range(12)}
    out = {"reflections_with_four_fixed_ports": len(mirrors),
           "reflections_fixing_a_port": {str(p): len(v) for p, v in by_port.items()},
           "ports_fixed_by_a_reflection_that_admits_a_code_map": {
               str(p): [list(g) for g in admits if g[p] == p] for p in range(12)}, "levels": {}}
    for level, path in ARCHIVES.items():
        with np.load(C.ROOT / path, allow_pickle=False) as z:
            graph, reverse, rows, mouths = z["neighbors"], z["reverse"], z["primary_rows"], z["mouths"]
            seed = int(z["seed"])
        _, loads = native_inputs(graph, reverse, rows)
        decisions = rows[:, 4:7] >> 4
        births = []
        for owner in range(len(loads)):
            for slot in range(3):
                if decisions[owner, slot] == 1 and loads[owner] == 2:
                    peer, back = int(graph[owner, slot]), int(reverse[owner, slot])
                    a, b = int(mouths[owner, slot]), int(mouths[peer, back])
                    fixing = [g for g in mirrors if g[a] == a and g[b] == b]
                    births.append([owner, peer, a, b, len(fixing), sum(1 for g in fixing if g in admits)])
        out["levels"][str(level)] = {
            "archive": path, "archive_sha256": C.digest(C.ROOT / path), "seed": seed, "owners": len(loads),
            "strict_births": len(births),
            "births_with_a_seam_fixing_reflection_that_admits_a_code_map": sum(1 for b in births if b[5]),
            "births": {"columns": ["double owner", "vacancy owner", "mouth at the double end",
                                   "mouth at the vacancy end", "reflections fixing both mouths",
                                   "of these with a code map"], "rows": births}}
    return out


def main():
    check = C.self_check()
    table, solutions = parts_abc()

    def tally(key, det):
        counts = {}
        for r in table:
            if r["det"] == det:
                e = r[key]
                label = (f"linear dim {e['linear_solution_dim']}, unitary map {'yes' if e['unitary_map_exists'] else 'no'}; "
                         f"antilinear dim {e['antilinear_solution_dim']}, "
                         f"antiunitary map {'yes' if e['antiunitary_map_exists'] else 'no'}")
                counts[label] = counts.get(label, 0) + 1
        return counts

    names = {tuple(range(12)): "identity", HALF_TURN_Z: "half turn about the electric axis",
             MIRROR_X: "mirror x", MIRROR_Y: "mirror y"}
    code_maps, explicit = {}, []
    for g, (antilinear, basis) in solutions.items():
        colour, weak = unitary_representative(basis)
        assert verify_literal(g, antilinear, colour, weak)
        code_maps[names[g]] = (antilinear, colour, weak)
        explicit.append({"map": list(g), "name": names[g], "antiunitary": antilinear,
                         "colour_block": str(colour.tolist()), "weak_block": str(weak.tolist()),
                         "verified_on_literal_projectors_and_charge_reader": True})
    inversion = next(r for r in table if tuple(r["map"]) == INVERSION)

    def short(r):
        return {"map": r["map"], "fixed_ports": r["fixed_ports"], "image_of_electric_axis": r["image_of_electric_axis"]}

    def line(r):
        a, b = r["generators"], r["generators_and_charge_reader"]
        return [r["map"], r["det"], r["fixed_ports"], r["image_of_electric_axis"],
                *(e[k] for e in (a, b) for k in ("linear_solution_dim", "unitary_map_exists",
                                                 "antilinear_solution_dim", "antiunitary_map_exists"))]

    result = {
        **C.header([C.LAW, C.STRICT_WRITE, C.CARRIER, C.FRAMES, C.PULSE_SOURCE, C.SPEC, C.MANIFEST, CELL_CHART,
                    "model/candidate_laws/reciprocal_seam/engine.py", *ARCHIVES.values()], seed=2026120113),
        "seed_note": "seed of the registered Level 1 and Level 2 runs read in part G; parts A to F read no run",
        "self_check": check,
        "A_generators_alone": {"proper_maps": tally("generators", 1),
                               "improper_maps": tally("generators", -1),
                               "port_inversion_of_the_row_solution": inversion["generators"]},
        "B_generators_and_charge_reader": {
            "proper_maps": tally("generators_and_charge_reader", 1),
            "improper_maps": tally("generators_and_charge_reader", -1),
            "port_inversion_of_the_row_solution": inversion["generators_and_charge_reader"],
            "improper_maps_with_an_antiunitary_map": [
                short(r) for r in table
                if r["det"] == -1 and r["generators_and_charge_reader"]["antiunitary_map_exists"]],
            "proper_maps_with_a_unitary_map": [
                short(r) for r in table
                if r["det"] == 1 and r["generators_and_charge_reader"]["unitary_map_exists"]],
            "note": "a one-dimensional solution space without an invertible element is the colour block alone: "
                    "it vanishes on the two weak levels (asserted for every such space)",
            "half_turn_about_the_normal_of_each_mirror_through_the_electric_axis": [
                {"mirror": name, "half_turn": list(turn), "det": row["det"],
                 "image_of_electric_axis": row["image_of_electric_axis"],
                 "unitary_map_with_charge_reader": row["generators_and_charge_reader"]["unitary_map_exists"]}
                for name, mirror in (("mirror x", MIRROR_X), ("mirror y", MIRROR_Y))
                for turn in [tuple(INVERSION[mirror[p]] for p in range(12))]
                for row in [next(r for r in table if tuple(r["map"]) == turn)]]},
        "C_explicit_code_maps": explicit,
        "D_write_and_exchange": part_d(code_maps),
        "E_finite_turns": part_e(),
        "F_face_step": part_f(),
        "G_mouths": part_g(table),
        "all_120_maps": {
            "columns": ["map", "det", "fixed ports", "image of the electric axis",
                        "generators: linear dim", "unitary map", "antilinear dim", "antiunitary map",
                        "with the charge reader: linear dim", "unitary map", "antilinear dim", "antiunitary map"],
            "rows": [line(r) for r in table]},
    }
    C.write("solve-maps.json", result)
    brief = {k: v for k, v in result.items() if k not in ("all_120_maps", "inputs_sha256")}
    brief["G_mouths"] = {k: v for k, v in brief["G_mouths"].items() if k != "levels"}
    brief["G_levels"] = {lvl: {k: v for k, v in d.items() if k != "births"}
                         for lvl, d in result["G_mouths"]["levels"].items()}
    print(C.compact(brief))


if __name__ == "__main__":
    main()
