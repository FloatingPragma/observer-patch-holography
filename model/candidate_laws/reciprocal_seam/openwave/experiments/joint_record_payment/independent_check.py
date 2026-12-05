"""Row 19, experiment E: independent recomputation, with the store and the operations that the census leaves out.

From the RER root, with SymPy:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/joint_record_payment/independent_check.py

It shares no code with pay_census.py or pay_census_kernel.mjs. The law is written out here from the specification
(SPEC.md, "Material repair and booked measurements" and "Electric seams") and from ENGINE.md of the Large Defect
Collider: charges (0, 1, 1, 1, 0, -3, -3) in thirds of e; the strict write of a double and a vacancy into an upper
and lower pair with amplitude +1/2 and a lower and upper pair with amplitude -1/2, for each of two coins; the flux
rule E' = E + Q(a)' - Q(a); the booked exchange with the same flux update; the face step B' = B - h C^T E, then
E' = E + h C B', with h = 1/3. One registered function, electric.repair_terms, is imported once, to check that the
strict write written here equals the registered one on both orientations.

Arms of one pair: I, the pair as the strict write leaves it; F, the same pair after a known sign reversal of one
member (sign -1 on the lower weak level); D, the fair unread mixture of I and F. The joint reading of a seam is
the probability of the odd outcome of the exchange with its flux transport.

Parts
  1  the joint reading of the pair's seam in the three arms, with and without flux transport
  2  the booked exchange of a member with an outside neighbour, on a chain of four owners
  3  one signed port pulse on one member: the phase pi/6 on one of the twelve directions of the weak doublet
  4  the face step on a triangle and every sequence of one to four operations; the orbit of the face step; a
     booking conditioned on a sharp record
  5  the strict-write adjoint with its gap weight, link coherent and link unread
  6  the planted two-rung store, read as a sharp record of its rung, with two changes under which that reader has
     to return equal arms
  7  the commissioned exchange-strength ledger of openwave/row_19/COMPACT_COUPLING_WORK.md applied to the electric
     pair: the Hamiltonian is a sum of exchange projectors with supplied gains, and the pointer of its reversible
     ledger takes up the mean of the projector times the change of the gain
  8  the cited lines of that ledger and of the operations that the census of pay_census.py leaves out. This part
     checks that each line holds its text. The statement that none of these operations couples the exchange
     parity to a store is a reading of those lines and no computation of this script.
Writes independent-check.json beside this file.
"""
from fractions import Fraction as Fr
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import os
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

RELEASE = "20261203-electric-seams-v1"
L = "model/candidate_laws/reciprocal_seam/"
INPUTS = [L + "electric.py", "model/experiments/joined_seam/replay.py", "model/executable_model/carrier.py",
          L + "SPEC.md", L + "openwave/row_19/COMPACT_COUPLING_WORK.md"]
Q = (0, 1, 1, 1, 0, -3, -3)
LOAD = (0, 1, 1, 1, 1, 1, 2)
VAC, UP, DN, DBL = 0, 4, 5, 6
H = Fr(1, 3)
WIDTH, ROW, SHORT = 150, 400, 40

# (class, what, path from the RER root, line, text that the line has to contain)
SOURCES = [
    ("commissioned store", "exchange projector and Hamiltonian with supplied gains",
     L + "openwave/row_19/COMPACT_COUPLING_WORK.md", 13, "be the collider's exchange projector on seam"),
    ("commissioned store", "clock that exposes a chosen generator", L + "openwave/row_19/COMPACT_COUPLING_WORK.md", 13,
     "A separate clock superposes exposure to a chosen generator with a reference"),
    ("commissioned store", "the occupied ray is the same along a gain history",
     L + "openwave/row_19/COMPACT_COUPLING_WORK.md", 30, "Along any such gain history the occupied ray is identical"),
    ("commissioned store", "supplied reversible ledger", L + "openwave/row_19/COMPACT_COUPLING_WORK.md", 32,
     "This support is a supplied reversible ledger for the controlled Hamiltonian"),
    ("commissioned store", "apparatus of the release before the electric one",
     L + "openwave/row_19/COMPACT_COUPLING_WORK.md", 3, "The collider figures on this page use the commissioned source at the archived revision"),
    ("commissioned reader", "exchange reader of the collider", L + "openwave/row_19/LEVEL13_PAIR_ENERGY.md", 5,
     "Commissioning the collider's exchange reader on those exact mouths"),
    ("commissioned reader", "exchange exposure of the compact probe", L + "openwave/row_26/compact_probe/README.md", 3,
     "an exterior number meter distinguishes the two preparation addresses at exchange exposure 12"),
    ("registered operation", "chart of the terminal trial, composed on the admitted stock", L + "SPEC.md", 21,
     "Compose the native chart and the common port exposure on the admitted stock"),
    ("registered reader", "coherent comparison that reads the cost of copying the orientation", L + "SPEC.md", 20,
     "A separate coherent comparison measures the cost of copying that orientation"),
    ("registered reader", "terminal pointers and analyzers", L + "SPEC.md", 21,
     "The terminal material pointers sum Born probabilities over unread electric-link sectors"),
    ("registered reader", "internal analyzers of the terminal comparison", L + "SPEC.md", 22,
     "24 internal analyzers and one idle setting"),
    ("registered reader", "electric shot", L + "SPEC.md", 31, "reads one flux outcome per enrolled seam"),
    ("registered operation", "the hand's exposure is set by the booking", L + "coupled/coupled_run.cpp", 231,
     "unsigned outbound=12*table.length[chart]+ticks+12;"),
    ("declared operation", "pi/2 contact of the joined-seam prototype", "model/experiments/joined_seam/README.md", 35,
     "contact creates $(u+iv)/\\sqrt{2}$ up to common phase"),
    ("declared operation", "free flight under the sum of the free seam generators", "model/experiments/joined_seam/README.md", 49,
     "Under the sum of the free seam generators, stocks move with their loads"),
]


def require(test, why):
    if not test:
        raise SystemExit("FAILED: " + why)


# ---------------------------------------------------------------- words: (stocks, fluxes per seam, face value, extra)
class Net:
    def __init__(self, n, seams, face=None):
        self.n, self.seams, self.face = n, [tuple(s) for s in seams], face
        self.idx = {s: i for i, s in enumerate(self.seams)}

    def blank(self, stocks, extra=()):
        return (tuple(stocks), tuple(Fr(0) for _ in self.seams), Fr(0), tuple(extra))

    def strict(self, psi, a, b):
        i = self.idx[(a, b)]
        out = {}
        for (st, fl, m, ex), amp in psi.items():
            x, y = st[a], st[b]
            if {x, y} != {VAC, DBL}:
                out[(st, fl, m, ex)] = out.get((st, fl, m, ex), 0) + amp
                continue
            for coin in (0, 1):
                for (u, v), s in (((UP, DN), Fr(1, 2)), ((DN, UP), Fr(-1, 2))):
                    st2 = list(st)
                    st2[a], st2[b] = u, v
                    fl2 = list(fl)
                    fl2[i] += Q[u] - Q[x]
                    key = (tuple(st2), tuple(fl2), m, ex + (("coin", a, b, coin, LOAD[x] - LOAD[y]),))
                    out[key] = out.get(key, 0) + amp * s
        return {k: v for k, v in out.items() if v != 0}

    def swap_word(self, w, a, b, transport=True):
        st, fl, m, ex = w
        i = self.idx[(a, b)] if (a, b) in self.idx else self.idx[(b, a)]
        st2 = list(st)
        st2[a], st2[b] = st[b], st[a]
        fl2 = list(fl)
        if transport:
            sign = 1 if (a, b) in self.idx else -1     # flux stored from the lower owner of the seam tuple
            fl2[i] += sign * (Q[st[b]] - Q[st[a]])
        return (tuple(st2), tuple(fl2), m, ex)

    def swap(self, psi, a, b):
        return {self.swap_word(w, a, b): v for w, v in psi.items()}

    def odd(self, mix, a, b, transport=True):
        ov = 0
        for p, psi in mix:
            for w, v in psi.items():
                ov += p * v * psi.get(self.swap_word(w, a, b, transport), 0)
        return (1 - ov) / 2

    def face_step(self, psi, inverse=False):
        cyc = self.face
        edges = list(zip(cyc, cyc[1:] + cyc[:1]))

        def val(fl, x, y):
            return fl[self.idx[(x, y)]] if (x, y) in self.idx else -fl[self.idx[(y, x)]]

        def add(fl, x, y, d):
            if (x, y) in self.idx:
                fl[self.idx[(x, y)]] += d
            else:
                fl[self.idx[(y, x)]] -= d
        out = {}
        for (st, fl, m, ex), amp in psi.items():
            fl2 = list(fl)
            if not inverse:
                m2 = m - H * sum(val(fl2, x, y) for x, y in edges)
                for x, y in edges:
                    add(fl2, x, y, H * m2)
            else:
                for x, y in edges:
                    add(fl2, x, y, -H * m)
                m2 = m + H * sum(val(fl2, x, y) for x, y in edges)
            key = (st, tuple(fl2), m2, ex)
            require(key not in out, "the face step merged two words")
            out[key] = amp
        return out

    def storage(self, w):
        st, fl, m, ex = w
        cyc = self.face
        circ = sum((fl[self.idx[(x, y)]] if (x, y) in self.idx else -fl[self.idx[(y, x)]])
                   for x, y in zip(cyc, cyc[1:] + cyc[:1]))
        return (sum(f * f for f in fl) + m * m - H * m * circ) / 2


def law(mix, f=lambda w: w):
    out = {}
    for p, psi in mix:
        for w, v in psi.items():
            out[f(w)] = out.get(f(w), 0) + p * v * v
    return {k: v for k, v in out.items() if v != 0}


def reverse(psi, owner):
    return {w: (-v if w[0][owner] == DN else v) for w, v in psi.items()}


def arms(psi, owner):
    f = reverse(psi, owner)
    return {"I": [(1, psi)], "F": [(1, f)], "D": [(Fr(1, 2), psi), (Fr(1, 2), f)]}


def strs(d):
    return {str(k): str(v) for k, v in d.items()}


def named(orient):
    return "double at owner 0" if orient == (DBL, VAC) else "double at owner 1"


# ---------------------------------------------------------------- 0. the strict write written here equals the registered one
def registered_write():
    from model.candidate_laws.reciprocal_seam.electric import repair_terms

    for x, y in ((DBL, VAC), (VAC, DBL)):
        net = Net(2, [(0, 1)])
        mine = net.strict({net.blank((x, y)): Fr(1)}, 0, 1)
        mine_set = sorted((w[0], w[1][0], v) for w, v in mine.items())
        reg = {}
        for t in repair_terms(x, y, 0):
            k = ((t.left, t.right), Fr(t.flux))
            reg[k] = reg.get(k, []) + [sp.nsimplify(t.amplitude)]
        reg_set = sorted((k[0], k[1], Fr(str(a))) for k, amps in reg.items() for a in amps)
        require(mine_set == reg_set, "the strict write written here differs from electric.repair_terms")
    return True


# ---------------------------------------------------------------- 1. formed and reversed pair: joint reading
def joint_reading():
    res = {}
    for x, y in ((DBL, VAC), (VAC, DBL)):
        net = Net(2, [(0, 1)])
        psi = net.strict({net.blank((x, y)): Fr(1)}, 0, 1)
        A = arms(psi, 0)
        require(law(A["I"]) == law(A["F"]), "a sharp record reads the arm")
        res[named((x, y))] = {"with flux transport": {k: str(net.odd(m, 0, 1)) for k, m in A.items()},
                              "without flux transport": {k: str(net.odd(m, 0, 1, transport=False)) for k, m in A.items()}}
    return res


# ---------------------------------------------------------------- 2. outside exchange of a member
def outside_exchange():
    fine = (1, 2, 3, UP, DN)
    columns = ["pair", "member", "neighbour", "odd_before_I_F", "odd_after_I_F", "sharp_law_equal",
               "other_bonds_equal_after", "declared_generator_change_on_pair_seam_I_minus_F"]
    rows, tally = [], {"cases": 0, "sharp_law_equal_in_both_arms": 0, "other_bonds_equal_after": 0,
                       "declared_generator_change_on_the_pair_seam_I_minus_F": {}, "pair_seam_odd_after_I_F_by_neighbour": {}}
    for orient in ((DBL, VAC), (VAC, DBL)):
        for member in (0, 1):
            for kind in ("vacancy", "double", "single", "pair member"):
                # owners 0, 1 the pair; 2 the neighbour of the member; 3 the partner of the neighbour when it is formed
                net = Net(4, [(0, 1), (0, 2), (1, 2), (2, 3)])
                seam = (min(member, 2), max(member, 2))
                mixes = {"I": [], "F": []}
                if kind == "single":
                    inputs = [(Fr(1, 5), s) for s in fine]
                elif kind == "pair member":
                    inputs = [(Fr(1), DBL)]
                else:
                    inputs = [(Fr(1), VAC if kind == "vacancy" else DBL)]
                for p, s in inputs:
                    st = list(orient) + [s, VAC]
                    psi = net.strict({net.blank(st): Fr(1)}, 0, 1)
                    if kind == "pair member":
                        psi = net.strict(psi, 2, 3)
                    A = arms(psi, 0)
                    for k in ("I", "F"):
                        mixes[k] += [(p * q, net.swap(ph, *seam)) for q, ph in A[k]]
                before = {k: net.odd([(p, net.swap(ph, *seam)) for p, ph in m], 0, 1) for k, m in mixes.items()}
                after = {k: net.odd(m, 0, 1) for k, m in mixes.items()}
                # declared bond generator on the touched bonds: 8 contrast^2 + odd; only the pair seam reads the arm
                gen = {k: {s: sum(p * v * v * 8 * (LOAD[w[0][s[0]]] - LOAD[w[0][s[1]]]) ** 2
                                  for p, ph in m for w, v in ph.items()) + net.odd(m, *s)
                           for s in net.seams} for k, m in mixes.items()}
                row = {"odd_before_I_F": [str(before["I"]), str(before["F"])],
                       "odd_after_I_F": [str(after["I"]), str(after["F"])],
                       "sharp_law_equal": law(mixes["I"]) == law(mixes["F"]),
                       "other_bonds_equal_after": all(gen["I"][s] == gen["F"][s] for s in net.seams if s != (0, 1)),
                       "declared_generator_change_on_pair_seam_I_minus_F":
                           str((after["I"] - before["I"]) - (after["F"] - before["F"]))}
                rows.append([named(orient), member, kind] + [row[name] for name in columns[3:]])
                tally["cases"] += 1
                tally["sharp_law_equal_in_both_arms"] += row["sharp_law_equal"]
                tally["other_bonds_equal_after"] += row["other_bonds_equal_after"]
                d = row["declared_generator_change_on_pair_seam_I_minus_F"]
                tally["declared_generator_change_on_the_pair_seam_I_minus_F"][d] = \
                    tally["declared_generator_change_on_the_pair_seam_I_minus_F"].get(d, 0) + 1
                key = f"{kind}: {row['odd_after_I_F'][0]}, {row['odd_after_I_F'][1]}"
                tally["pair_seam_odd_after_I_F_by_neighbour"][key] = tally["pair_seam_odd_after_I_F_by_neighbour"].get(key, 0) + 1
    return {"chain": "owners 0 and 1 the pair, owner 2 the neighbour of the member, owner 3 the partner of a formed neighbour",
            "tally": tally, "cases": {"columns": columns, "rows": rows}}


# ---------------------------------------------------------------- 3. one signed port pulse on one member
def pulse():
    phi = (1 + sp.sqrt(5)) / 2
    verts = []
    for s1, s2 in product((1, -1), repeat=2):
        for v in ((0, s1, s2 * phi), (s1, s2 * phi, 0), (s2 * phi, 0, s1)):
            verts.append(sp.Matrix(v) / sp.sqrt(1 + phi ** 2))
    sx, sy, sz = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])
    formed = (2 + sp.sqrt(3)) / 4
    closed = {"0": sp.Integer(0), "(2 - sqrt 3)(5 - sqrt 5)/40": (2 - sp.sqrt(3)) * (5 - sp.sqrt(5)) / 40,
              "(2 - sqrt 3)(5 + sqrt 5)/40": (2 - sp.sqrt(3)) * (5 + sp.sqrt(5)) / 40}
    formed_cases, reversed_counts, equal_laws, cases = 0, {name: 0 for name in closed}, 0, 0
    for n in verts:
        P = (sp.eye(2) + n[0] * sx + n[1] * sy + n[2] * sz) / 2     # rank-one projector on the weak doublet (UP, DN)
        for theta in (sp.pi / 6, -sp.pi / 6):
            U = sp.eye(2) + (sp.exp(sp.I * theta) - 1) * P
            for orient in ((DBL, VAC), (VAC, DBL)):
                for member in (0, 1):
                    net = Net(2, [(0, 1)])
                    psi = net.strict({net.blank(orient): Fr(1)}, 0, 1)
                    laws = {}
                    for arm, ph in (("I", psi), ("F", reverse(psi, 0))):
                        out = {}
                        for (st, fl, m, ex), amp in ph.items():
                            old = st[member]
                            for new in (UP, DN):
                                c = U[(UP, DN).index(new), (UP, DN).index(old)]
                                st2 = list(st)
                                st2[member] = new
                                fl2 = list(fl)
                                fl2[0] += (Q[new] - Q[old]) * (1 if member == 0 else -1)
                                key = (tuple(st2), tuple(fl2), m, ex)
                                out[key] = out.get(key, 0) + c * sp.Rational(amp.numerator, amp.denominator)
                        laws[arm] = {w: sp.simplify(sp.expand(v * sp.conjugate(v))) for w, v in out.items()}
                        ov = sum(sp.conjugate(out.get(net.swap_word(w, 0, 1), 0)) * v for w, v in out.items())
                        r = sp.nsimplify(sp.simplify(sp.expand((1 - ov) / 2)))
                        if arm == "I":
                            formed_cases += sp.simplify(r - formed) == 0
                        else:
                            names = [name for name, value in closed.items() if abs(complex(sp.N(r - value, 30))) < 1e-20]
                            require(len(names) == 1 and sp.simplify(sp.expand_complex(r - closed[names[0]])) == 0,
                                    "the reversed pair reads none of the three closed forms")
                            reversed_counts[names[0]] += 1
                    equal_laws += all(sp.simplify(laws["I"].get(w, 0) - laws["F"].get(w, 0)) == 0
                                      for w in set(laws["I"]) | set(laws["F"]))
                    cases += 1
    return {"pulse": "U = I + (exp(i theta) - 1) P_n on the weak doublet, theta = pi/6 and -pi/6, n the twelve icosahedral directions",
            "cases": cases, "cases_in_which_the_formed_pair_reads_(2 + sqrt 3)/4": int(formed_cases),
            "pair_seam_odd_after_formed_float": float(formed),
            "pair_seam_odd_after_reversed_counts": reversed_counts,
            "pair_seam_odd_after_reversed_floats": {name: float(value) for name, value in closed.items()},
            "cases_with_every_sharp_record_law_equal_in_both_arms": int(equal_laws)}


# ---------------------------------------------------------------- 4. face step on a triangle and the census of sequences
def triangle():
    tri = Net(3, [(0, 1), (0, 2), (1, 2)], face=(0, 1, 2))
    ops = [("x", (0, 1)), ("x", (0, 2)), ("x", (1, 2)), ("r", (0, 1)), ("r", (0, 2)), ("r", (1, 2)), ("s", False), ("s", True)]

    def act(op, psi):
        k, a = op
        if k == "x":
            return tri.swap(psi, *a)
        if k == "r":
            new = tri.strict(psi, *a)
            require(set(new) == set(psi), "a strict write fired after formation")
            return new
        return tri.face_step(psi, inverse=a)

    one = {}
    for orient in ((DBL, VAC), (VAC, DBL)):
        psi = tri.strict({tri.blank(list(orient) + [UP]): Fr(1)}, 0, 1)
        A = arms(psi, 0)
        stepped = {k: [(p, tri.face_step(ph)) for p, ph in m] for k, m in A.items()}
        one[named(orient)] = {
            "pair_seam_odd_after_one_step": {k: str(tri.odd(m, 0, 1)) for k, m in stepped.items()},
            "storage_law_before": strs(dict(sorted(law(A["I"], tri.storage).items()))),
            "storage_law_after": strs(dict(sorted(law(stepped["I"], tri.storage).items())))}

    census = {"sequences": 0, "equal_sharp_law_in_all_arms": 0, "storage_law_conserved_on_steps": 0, "steps": 0,
              "pair_seam_odd_I_and_F": {}, "seam_whose_joint_reading_tells_the_arms_apart": {}}

    def visit(state, depth):
        for op in ops:
            new = {k: [(p, act(op, ph)) for p, ph in m] for k, m in state.items()}
            census["sequences"] += 1
            census["equal_sharp_law_in_all_arms"] += law(new["I"]) == law(new["F"]) == law(new["D"])
            if op[0] == "s":
                census["steps"] += 1
                census["storage_law_conserved_on_steps"] += all(law(new[k], tri.storage) == law(state[k], tri.storage)
                                                                for k in new)
            key = f"{tri.odd(new['I'], 0, 1)}, {tri.odd(new['F'], 0, 1)}"
            census["pair_seam_odd_I_and_F"][key] = census["pair_seam_odd_I_and_F"].get(key, 0) + 1
            readers = [f"{a}-{b}" for a, b in tri.seams if tri.odd(new["I"], a, b) != tri.odd(new["F"], a, b)]
            require(len(readers) <= 1, "two seams read the arm")
            r = readers[0] if readers else "no seam"
            census["seam_whose_joint_reading_tells_the_arms_apart"][r] = \
                census["seam_whose_joint_reading_tells_the_arms_apart"].get(r, 0) + 1
            if depth < 4:
                visit(new, depth + 1)

    for third in range(7):
        for orient in ((DBL, VAC), (VAC, DBL)):
            psi = tri.strict({tri.blank(list(orient) + [third]): Fr(1)}, 0, 1)
            visit(arms(psi, 0), 1)

    # the orbit of the face step: the words of a chart form no finite set that the step maps to itself
    net = Net(3, [(0, 1), (0, 2), (1, 2)], face=(0, 1, 2))
    w = {((UP, DN, VAC), (Fr(3), Fr(0), Fr(0)), Fr(0), ()): Fr(1)}
    seen, dens = set(), []
    for _ in range(12):
        (key,) = w
        seen.add(key)
        dens.append(max(x.denominator for x in key[1] + (key[2],)))
        w = net.face_step(w)

    # a booking conditioned on a sharp record (exchange 0-1 when owner 0 holds the double) sends two words to one
    net = Net(2, [(0, 1)])
    w1 = net.blank((DBL, VAC))
    w2 = net.swap_word(w1, 0, 1)
    cond = lambda word: net.swap_word(word, 0, 1) if word[0][0] == DBL else word       # noqa: E731
    return {"one_face_step": one, "sequences_of_one_to_four_operations": census,
            "face_step_orbit": {"steps": 12, "distinct_words": len(seen), "largest_denominators": dens},
            "booking_conditioned_on_a_sharp_record_sends_two_words_to_one": w1 != w2 and cond(w1) == cond(w2)}


# ---------------------------------------------------------------- 5. strict-write adjoint (transposition blank <-> written)
def adjoint():
    res = {}
    for orient in ((DBL, VAC), (VAC, DBL)):
        net = Net(2, [(0, 1)])
        blank = net.blank(orient)
        written = net.strict({blank: Fr(1)}, 0, 1)
        A = arms(written, 0)
        coh = {k: sum(p * sum(written.get(w, 0) * v for w, v in ph.items()) ** 2 for p, ph in m) for k, m in A.items()}
        # link unread: written image with the flux label dropped; each flux sector projected separately
        nolink = {}
        for (st, fl, m, ex), v in written.items():
            nolink[(st, ex)] = nolink.get((st, ex), 0) + v
        unread = {}
        for k, m in A.items():
            tot = 0
            for p, ph in m:
                for f in {w[1] for w in ph}:
                    tot += p * sum(nolink.get((w[0], w[3]), 0) * v for w, v in ph.items() if w[1] == f) ** 2
            unread[k] = tot
        res[named(orient)] = {"gap_spent_link_coherent": strs(coh), "gap_spent_link_unread": strs(unread)}
    return res


# ---------------------------------------------------------------- 6. planted store, read by a sharp-word reader
def planted_store():
    net = Net(2, [(0, 1)])
    psi = net.strict({net.blank((DBL, VAC)): Fr(1)}, 0, 1)
    f = reverse(psi, 0)

    def with_rung(ph, r):
        return {(w[0], w[1], w[2], w[3] + (("rung", r),)): v for w, v in ph.items()}

    def planted(ph):
        """Transposition |I, 0> <-> |F, 1>, identity on the complement, on a wave with a store rung."""
        I0, F1 = with_rung(psi, 0), with_rung(f, 1)
        cI = sum(I0.get(w, 0) * v for w, v in ph.items())
        cF = sum(F1.get(w, 0) * v for w, v in ph.items())
        out = dict(ph)
        for w, v in I0.items():
            out[w] = out.get(w, 0) - cI * v + cF * v
        for w, v in F1.items():
            out[w] = out.get(w, 0) - cF * v + cI * v
        return {w: v for w, v in out.items() if v != 0}

    rung = lambda w: w[3][-1][1]                                                  # noqa: E731
    blind = lambda w: (w[0], w[1])                                                # noqa: E731
    res = {"store": "two rungs, coupled by the transposition of |I, rung 0> and |F, rung 1>; rung spacing one exchange unit",
           "law_of_the_rung_after_the_transposition_from_rung_0": {
               arm: strs(law([(1, planted(with_rung(ph, 0)))], rung)) for arm, ph in (("I", psi), ("F", f))}}
    # change 1: the reader drops the store register and reads stocks and fluxes only
    res["reader_without_the_store_register_tells_the_arms_apart"] = \
        law([(1, planted(with_rung(psi, 0)))], blind) != law([(1, planted(with_rung(f, 0)))], blind)
    # change 2: the reversal is placed on the lower weak level of a word that the pair does not hold, so F equals I
    f_bad = {w: (-v if w[0][1] == VAC else v) for w, v in psi.items()}
    res["reader_tells_the_arms_apart_when_the_reversal_touches_no_word_of_the_pair"] = \
        law([(1, planted(with_rung(psi, 0)))], rung) != law([(1, planted(with_rung(f_bad, 0)))], rung)
    return res


# ---------------------------------------------------------------- 7. the commissioned exchange-strength ledger
def exchange_strength_ledger():
    """openwave/row_19/COMPACT_COUPLING_WORK.md: H = sum of w_e D_e with D_e the exchange projector of seam e and
    supplied gains w_e. Its reversible ledger takes up <D_e> times the lowering of the gain while the occupied ray
    is the same. On the electric pair D of the pair's seam, with flux transport, is the odd projector (I - S)/2."""
    net = Net(2, [(0, 1)])
    psi = net.strict({net.blank((DBL, VAC)): Fr(1)}, 0, 1)
    A = arms(psi, 0)
    start, end = Fr(1), Fr(3, 4)
    f = A["F"][0][1]
    eigen = {"I": net.swap(psi, 0, 1) == {w: -v for w, v in psi.items()}, "F": net.swap(f, 0, 1) == f}
    loads = sorted({tuple(LOAD[s] for s in w[0]) for w in psi} | {tuple(LOAD[s] for s in w[0]) for w in net.swap(psi, 0, 1)})
    return {"hamiltonian": "supplied gain of the pair's seam times its exchange projector, the odd projector (I - S)/2",
            "gain_from": str(start), "gain_to": str(end),
            "ledger_takes_up_exchange_units": {k: str((start - end) * net.odd(m, 0, 1)) for k, m in A.items()},
            "the_formed_pair_is_the_odd_eigenvector_of_the_exchange": eigen["I"],
            "the_reversed_pair_is_the_even_eigenvector_of_the_exchange": eigen["F"],
            "load_words_of_the_pair_and_of_its_exchange": [list(x) for x in loads],
            "reading": "each arm is an eigenvector of the supplied Hamiltonian or a mixture of two, so the ramp "
                       "changes no stock, load, flux or joint reading of the arm; the amount on the ledger is the "
                       "lowering of the supplied gain times the mean of the exchange projector, which is the exchange "
                       "term of the declared bond generator"}


# ---------------------------------------------------------------- 8. cited lines
def cited_lines():
    out = []
    for kind, what, path, line, text in SOURCES:
        lines = (ROOT / path).read_text().splitlines()
        require(text in lines[line - 1], f"citation moved: {path} line {line}: {text}")
        out.append({"class": kind, "what": what, "file": path, "line": line, "contains": text})
    return out


def layout(value, depth=0):
    """Compact JSON. A value of at most WIDTH characters stays on one line, an object opens one key per line,
    plain values and items of at most SHORT characters share a line, and a row of a table has its own line."""
    text = json.dumps(value)
    if len(text) <= WIDTH or not isinstance(value, (dict, list)):
        return text
    pad, close = " " * (depth + 1), " " * depth
    if isinstance(value, dict):
        body = [f"{json.dumps(key)}: {layout(item, depth + 1)}" for key, item in value.items()]
        return "{\n" + ",\n".join(pad + part for part in body) + "\n" + close + "}"
    items = [json.dumps(item) for item in value]
    if all(not isinstance(item, (dict, list)) or len(one) <= SHORT for item, one in zip(value, items)):
        body, line = [], ""
        for item in items:
            if line and len(line) + len(item) + 2 > WIDTH:
                body.append(line)
                line = ""
            line += (", " if line else "") + item
        body.append(line)
    elif all(len(item) <= ROW for item in items):
        body = items
    else:
        body = [layout(item, depth + 1) for item in value]
    return "[\n" + ",\n".join(pad + part for part in body) + "\n" + close + "]"


def main():
    result = {"release": RELEASE, "seed": None, "generated_by": "independent_check.py",
              "seed_note": "declared charts of two to four owners; no run of the registered seed is read",
              "inputs_sha256": {path: sha256((ROOT / path).read_bytes()).hexdigest() for path in INPUTS},
              "units": "declared bond generator and ledger in exchange units (odd exchange 1, squared load contrast 8)",
              "strict_write_equals_registered_repair_terms_on_both_orientations": registered_write(),
              "1_pair_seam_odd_reading": joint_reading(),
              "2_outside_exchange": outside_exchange(),
              "3_port_pulse": pulse(),
              "4_triangle": triangle(),
              "5_strict_write_adjoint": adjoint(),
              "6_planted_store_read_as_a_sharp_record": planted_store(),
              "7_exchange_strength_ledger": exchange_strength_ledger(),
              "8_cited_lines_checked": cited_lines()}
    plain = json.loads(json.dumps(result, default=str))
    text = layout(plain) + "\n"
    require(json.loads(text) == plain, "the layout changed a value")
    (HERE / "independent-check.json").write_text(text)
    t, c, p = plain["2_outside_exchange"]["tally"], plain["4_triangle"], plain["3_port_pulse"]
    s = c["sequences_of_one_to_four_operations"]
    print("1:", plain["1_pair_seam_odd_reading"])
    print("2:", t)
    print("3:", {k: v for k, v in p.items() if k != "pulse"})
    print("4:", c["one_face_step"], s, c["face_step_orbit"],
          "| conditioned booking sends two words to one:", c["booking_conditioned_on_a_sharp_record_sends_two_words_to_one"])
    print("5:", plain["5_strict_write_adjoint"])
    print("6:", plain["6_planted_store_read_as_a_sharp_record"])
    print("7:", {k: v for k, v in plain["7_exchange_strength_ledger"].items() if k != "reading"})
    print("8:", len(plain["8_cited_lines_checked"]), "cited lines hold their text")
    print("wrote independent-check.json")


if __name__ == "__main__":
    main()
