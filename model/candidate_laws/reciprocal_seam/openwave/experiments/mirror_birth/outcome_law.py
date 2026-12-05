"""Joint record of the mirror comparison (row 25): the complete outcome law of one native strict birth in the
native arm against the mirror arm at reflected settings, in exact probabilities.

From the RER root (about a minute and a half):

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/mirror_birth/outcome_law.py

Construction: owner A and owner B joined by one seam. The strict write is the registered repair_terms, the
booked exchange the registered swap_term (electric.py). A booked turn follows the registered terminal protocol on
the birth seam: exchange, turn pulse(p, t) of the delivered half at B's port p, return.

What the mirror arm reflects: every port label p becomes g(p); every analyzer becomes its image under the
antiunitary code map X K of solve_maps.py (port-frame analyzer p becomes port-frame analyzer g(p), a weak axis
becomes plus or minus itself); the collar orientation and the flux sign are kept when the seam ends stay and
reversed when the ends are exchanged; and a turn of exposure t at p becomes the turn of exposure -t at g(p). The
weak block of a turn rotates the weak level state about the weak axis of its port, and a reflection reverses the
sense of a rotation: X K takes pulse(p, t) to pulse(g(p), -t) at all twelve ports (checked below). The arm that
keeps the exposure sign is computed beside it under the name same-exposure arm. It compares a turn with the turn
of the inverse sense.

Parts
  1  static record (no turn): collar, flux and 36 analyzers per owner, three readers, native against mirror
  2  reflections without a code map: port-frame analyzers only, against the proper relabelling they equal
  3  turn records on the 157 registered trials with the terminal pair reader (seam unread): mirror arm and
     same-exposure arm
  4  controls: a proper relabelling, dwell pi, weakened mirror arms, planted phase, planted twist, the laws with
     exchanged frames and with conjugate projectors
Writes outcome-law.json beside this file.
"""
import sys

sys.dont_write_bytecode = True
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402
from common import (CD, CU, DOUBLE, DOWN, KR, MIRROR_X, MIRROR_Y, UP, VACANT, WHAT, VHAT, ZERO, Cx, cx,  # noqa: E402
                    fl, repair_terms, swap_term)

import sympy as sp  # noqa: E402

HALF = Fraction(1, 2)
# Code maps solved in solve_maps.py (part C): X K with X = colour (+) weak. Verified again below.
CODE_MAP = {"mirror x": (MIRROR_X, C.mat([[1, 0, 0], [0, -1, 0], [0, 0, -1]]), C.mat([[1, 0], [0, -1]])),
            "mirror y": (MIRROR_Y, C.mat([[1, 0, 0], [0, -1, 0], [0, 0, 1]]), C.mat([[1, 0], [0, 1]]))}
OUTCOMES = (1, 0, -1)


def verify_code_map(g, colour, weak, proj=None):
    X = C.block(colour, weak)
    q = C.mat([[C.CHARGE_THIRDS[1 + i] if i == j else 0 for j in range(5)] for i in range(5)])
    ok = C.meq(C.mm(X, q), C.mm(q, X)) and C.meq(C.mm(X, C.dag(X)), C.eye(5))
    return ok and all(C.meq(C.mm(X, C.mconj(C.generator(p, proj))), C.mm(C.generator(g[p], proj), X))
                      for p in range(12))


# ------------------------------------------------------------------ analyzers

def spectral(B):
    """Projectors on the outcomes +1, 0, -1 of an analyzer with B^3 = B."""
    B2 = C.mm(B, B)
    assert C.meq(C.mm(B2, B), B)
    return {1: C.mscale(HALF, C.madd(B2, B)), 0: C.madd(C.eye(5), B2, -1), -1: C.mscale(HALF, C.madd(B2, B, -1))}


def analyzer_menu(proj=None):
    """The 24 internal blades (registered probe_blades) and the 12 port-frame analyzers H_p of one owner."""
    menu = [("blade " + name, C.mat(blade.tolist())) for name, blade in C.probe_blades()]
    menu += [(f"port-frame {p}", C.generator(p, proj)) for p in range(12)]
    return menu


def weak_block(m):
    return [[m[CU][CU], m[CU][CD]], [m[CD][CU], m[CD][CD]]]


def reflect(B, colour, weak):
    """Conjugate of an analyzer under the antiunitary code map X K: X conj(B) X^dagger."""
    X = C.block(colour, weak)
    return C.mm(X, C.mm(C.mconj(B), C.dag(X)))


# ------------------------------------------------------------------ terms and readers

def birth(orientation, flux=0, phase=None):
    """Completed terms of the registered strict write. orientation 'DV': double at A, vacancy at B.
    Each term: (stock at A, stock at B, A's outward flux, amplitude, collar). `phase` plants a relative phase on
    the term (lower at A, upper at B): a control, no part of the law."""
    left, right = (DOUBLE, VACANT) if orientation == "DV" else (VACANT, DOUBLE)
    terms = []
    for t in repair_terms(left, right, flux):
        amp = cx(t.amplitude)
        if phase is not None and (t.left, t.right) == (DOWN, UP):
            amp = amp * phase
        terms.append((t.left, t.right, t.flux, amp, t.collar))
    assert len(terms) == 4
    return terms


def joint_law(terms, WA, WB, mode):
    """Outcome law of analyzer projectors WA[l] (weak block, at A) and WB[m] (at B) on a list of terms.
    sharp     : the seam flux is read; key (collar, flux, l, m)
    matter    : the seam is unread; key (collar, l, m)
    connected : pair-and-link meter; terms interfere when their flux difference equals the charge difference
                at A; key (collar, l, m)"""
    out = {}
    for i, (a1, b1, f1, amp1, c1) in enumerate(terms):
        for a2, b2, f2, amp2, c2 in terms:
            if c1 != c2:
                continue
            if mode == "connected":
                if f1 - f2 != C.CHARGE_THIRDS[a1] - C.CHARGE_THIRDS[a2]:
                    continue
            elif f1 != f2:
                continue
            weight = amp1.conj() * amp2
            for lam in OUTCOMES:
                x = WA[lam][a1 - UP][a2 - UP]
                if x.is_zero():
                    continue
                for mu in OUTCOMES:
                    y = WB[mu][b1 - UP][b2 - UP]
                    if y.is_zero():
                        continue
                    key = (c1, f1, lam, mu) if mode == "sharp" else (c1, lam, mu)
                    out[key] = out.get(key, ZERO) + weight * x * y
    for value in out.values():
        assert not value.im                       # every probability is real
    return {k: v.re for k, v in out.items() if v.re}


class Bank:
    """Analyzer projector sets with exact duplicates merged, and a memo of joint laws. Many of the 36 analyzers
    have the same weak block (every colour blade reads outcome 0 on a weak stock); a joint law is computed once
    per pair of distinct blocks and counted once per pair of analyzers."""

    def __init__(self):
        self.unique, self.memo, self.terms = [], {}, {}

    def add(self, blocks):
        flat = [blocks[lam][i][j] for lam in OUTCOMES for i in (0, 1) for j in (0, 1)]
        for uid, (other, _) in enumerate(self.unique):
            if all(x == y for x, y in zip(flat, other)):
                return uid
        self.unique.append((flat, blocks))
        return len(self.unique) - 1

    def law(self, terms_key, mode, ua, ub):
        key = (terms_key, mode, ua, ub)
        if key not in self.memo:
            if mode == "matter":                       # the seam unread: the sharp law summed over the flux
                out = {}
                for (c, f, lam, mu), v in self.law(terms_key, "sharp", ua, ub).items():
                    out[(c, lam, mu)] = out.get((c, lam, mu), KR.zero) + v
                self.memo[key] = out
            else:
                self.memo[key] = joint_law(self.terms[terms_key], self.unique[ua][1], self.unique[ub][1], mode)
        return self.memo[key]


BANK = Bank()


def compare(law_a, law_b, key_map=lambda k: k):
    """Number of entries compared and number of entries that differ (exact)."""
    mapped = {key_map(k): v for k, v in law_a.items()}
    keys = set(mapped) | set(law_b)
    differ = sum(1 for k in keys if mapped.get(k, KR.zero) != law_b.get(k, KR.zero))
    return len(keys), differ


def total(law):
    return sum(law.values(), KR.zero)


# ------------------------------------------------------------------ part 1: static record

def static_record(name, proj=None):
    g, colour, weak = CODE_MAP[name]
    assert verify_code_map(g, colour, weak, proj)
    menu = analyzer_menu(proj)
    native = [{lam: weak_block(P) for lam, P in spectral(B).items()} for _, B in menu]
    mirror = []
    for index, (label, B) in enumerate(menu):
        R = reflect(B, colour, weak)
        if label.startswith("port-frame"):
            assert C.meq(R, C.generator(g[index - 24], proj))      # port-frame p goes to port-frame g(p)
        mirror.append({lam: weak_block(P) for lam, P in spectral(R).items()})
    single = 0
    for a in range(36):                                            # one owner, sharp stock
        for lam in OUTCOMES:
            for m in (0, 1):
                assert native[a][lam][m][m] == mirror[a][lam][m][m]
                single += 1
    un, um = [BANK.add(b) for b in native], [BANK.add(b) for b in mirror]
    # the code map is fixed up to two unit phases; a second member (colour block times i) moves the images of
    # the twelve blades between colour and weak levels and must give the same outcome law
    second = [BANK.add({lam: weak_block(P) for lam, P in
                        spectral(reflect(B, C.mscale(C.IM, colour), weak)).items()}) for _, B in menu]
    BANK.terms.setdefault("DV", birth("DV"))
    second_entries = second_differ = 0
    for mode in ("sharp", "connected"):
        for a in range(36):
            for b in range(36):
                n, d = compare(BANK.law("DV", mode, un[a], un[b]), BANK.law("DV", mode, second[a], second[b]))
                second_entries += n
                second_differ += d
    report = {"mirror": name, "port_map": list(g), "single_owner_entries_equal": single,
              "distinct_weak_blocks_among_72_analyzers": len(set(un) | set(um)),
              "second_member_of_the_code_map_family_entries": second_entries,
              "second_member_of_the_code_map_family_entries_that_differ": second_differ, "comparisons": []}
    for orientation in ("DV", "VD"):
        other = "VD" if orientation == "DV" else "DV"
        for key in (orientation, other):
            BANK.terms.setdefault(key, birth(key))
        for mode in ("sharp", "matter", "connected"):
            kept, exchanged = [0, 0], [0, 0]
            if mode == "sharp":
                def key_map(k):
                    (coin, d_), f, lam, mu = k
                    return ((coin, -d_), -f, mu, lam)
            else:
                def key_map(k):
                    (coin, d_), lam, mu = k
                    return ((coin, -d_), mu, lam)
            for a in range(36):
                for b in range(36):
                    law = BANK.law(orientation, mode, un[a], un[b])
                    assert total(law) == KR.one
                    # seam ends kept: same preparation, reflected analyzers, collar and flux unchanged
                    n, d = compare(law, BANK.law(orientation, mode, um[a], um[b]))
                    kept[0] += n
                    kept[1] += d
                    # seam ends exchanged: reversed preparation, owners exchanged, contrast and flux sign reversed
                    n, d = compare(law, BANK.law(other, mode, um[b], um[a]), key_map)
                    exchanged[0] += n
                    exchanged[1] += d
            report["comparisons"].append({"preparation": orientation, "reader": mode, "analyzer_pairs": 1296,
                                          "ends_kept_entries": kept[0], "ends_kept_entries_that_differ": kept[1],
                                          "ends_exchanged_entries": exchanged[0],
                                          "ends_exchanged_entries_that_differ": exchanged[1]})
    return report, menu, native, mirror


def named_static(menu, native, mirror, g):
    """A few readings in words: owner, analyzer, probability in the native and in the mirror arm."""
    terms = birth("DV")
    rows = []

    def port(p):
        return 24 + p
    for p in (5, 0, 1):
        a = native[port(p)][-1][0][0].re           # Q_p clicks (outcome -1 of H_p) on the upper single
        b = mirror[port(p)][-1][0][0].re
        rows.append({"owner": "A (double end), seam read +e outward, A holds the upper single",
                     "native_analyzer": f"port-frame {p}, outcome: weak line Q_{p}",
                     "mirror_analyzer": f"port-frame {g[p]}, outcome: weak line Q_{g[p]}",
                     "native_probability": C.show(a), "native_float": fl(a),
                     "mirror_probability": C.show(b), "mirror_float": fl(b), "equal": a == b})
    for p, q in ((0, 5), (1, 4)):
        nat = joint_law(terms, native[port(p)], native[port(q)], "connected")
        mir = joint_law(terms, mirror[port(p)], mirror[port(q)], "connected")
        both = lambda law: sum((v for (c, lam, mu), v in law.items() if lam == -1 and mu == -1), KR.zero)
        rows.append({"owner": "A and B, pair-and-link meter",
                     "native_analyzer": f"port-frame {p} at A and port-frame {q} at B, outcome: both weak lines click",
                     "mirror_analyzer": f"port-frame {g[p]} at A and port-frame {g[q]} at B, same outcome",
                     "native_probability": C.show(both(nat)), "native_float": fl(both(nat)),
                     "mirror_probability": C.show(both(mir)), "mirror_float": fl(both(mir)),
                     "equal": both(nat) == both(mir)})
    return rows


# ------------------------------------------------------------------ part 2: reflections without a code map

def part2():
    """Static port-frame law with every port label p replaced by g(p), for all 60 orientation-reversing g."""
    BANK.terms.setdefault("DV", birth("DV"))
    uid = [BANK.add({lam: weak_block(P) for lam, P in spectral(C.generator(p)).items()}) for p in range(12)]

    def law(g):
        return {(mode, p, q): BANK.law("DV", mode, uid[g[p]], uid[g[q]])
                for mode in ("sharp", "connected") for p in range(12) for q in range(12)}

    def differ(a, b):
        return sum(compare(a[k], b[k])[1] for k in a)
    base = law(tuple(range(12)))
    entries = sum(compare(base[k], base[k])[0] for k in base)
    rows, differing, companions_equal = [], 0, 0
    for g in C.PORT_MAPS:
        if C.frame_matrix(g)[2] != -1:
            continue
        companion = tuple(MIRROR_X[g[p]] for p in range(12))            # proper relabelling: mirror x after g
        assert C.frame_matrix(companion)[2] == 1
        mine, other = law(g), law(companion)
        d_native, d_companion = differ(base, mine), differ(mine, other)
        differing += d_native > 0
        companions_equal += d_companion == 0
        if g[0] == 0 and g[3] == 3:                    # the five reflections that fix the mouth ports 3 and 0
            rows.append({"reflection": list(g), "fixed_ports": C.fixed_ports(g),
                         "entries_that_differ_from_native": d_native, "proper_companion": list(companion),
                         "entries_that_differ_from_the_proper_companion": d_companion,
                         "companion_entries_that_differ_from_native": differ(base, other)})
    assert len(rows) == 5
    return {"note": "288 analyzer settings (144 port-frame pairs, sharp and connected readers)",
            "entries_per_arm": entries, "improper_maps": 60,
            "improper_maps_whose_static_law_differs_from_native": differing,
            "improper_maps_whose_static_law_equals_that_of_the_proper_companion": companions_equal,
            "the_five_reflections_that_fix_mouth_ports_3_and_0": rows}


# ------------------------------------------------------------------ part 3: turn records

PAULI2 = C.PAULI_CX                                    # weak axes X, Y, Z of the registered terminal reader
AXES = ("X", "Y", "Z")
MENU = [[]] + [[(p, s)] for p in range(12) for s in (1, -1)] + [[(a, 1), (b, 1)] for a, b in permutations(range(12), 2)]
GROUPS = {"idle": [0], "single turns": list(range(1, 25)), "ordered pairs": list(range(25, 157))}
PREPARATIONS = {"DV": "double at A, vacancy at B", "VD": "vacancy at A, double at B"}


def weak_turn(word, proj=None, angle="pi/6"):
    """Weak block of the product of turns of a trial word [(port, sign), ...] (first entry acts first)."""
    U = C.eye(2)
    for p, sign in word:
        U = C.mm(C.pulse(p, angle if sign == 1 else "-" + angle, proj)[1], U)
    return U


def booked_return(terms, U):
    """Registered terminal protocol on the birth seam: exchange, turn U on the stock that arrived at B, return.
    The two exchanges are the registered swap_term; the turn updates no flux."""
    out = []
    for a, b, f, amp, collar in terms:
        t1 = swap_term(a, b, f)
        i = t1.right - UP                                           # the delivered half, at B
        for k in (0, 1):
            if U[k][i].is_zero():
                continue
            t2 = swap_term(t1.left, UP + k, t1.flux)
            out.append((t2.left, t2.right, t2.flux, amp * U[k][i], collar))
    return out


def terminal_table(terms):
    """Terminal pair reader with the seam unread: T[x][y] = sum over (collar, flux) sectors of the expectation
    of axis x at A (the returned, turned half) times axis y at B (the held half). Same definition as
    weak_pointers of coupled/electric_audit.py."""
    sectors = {}
    for a, b, f, amp, collar in terms:
        psi = sectors.setdefault((collar, f), {})
        psi[(a - UP, b - UP)] = psi.get((a - UP, b - UP), ZERO) + amp
    T = [[KR.zero] * 3 for _ in range(3)]
    for psi in sectors.values():
        for (a1, b1), x1 in psi.items():
            for (a2, b2), x2 in psi.items():
                w = x1.conj() * x2
                for x in range(3):
                    sa = PAULI2[x][a1][a2]
                    if sa.is_zero():
                        continue
                    for y in range(3):
                        sb = PAULI2[y][b1][b2]
                        if sb.is_zero():
                            continue
                        value = w * sa * sb
                        T[x][y] = T[x][y] + value.re
    return T


def pair_table(terms, connected):
    """Expectation of weak axis x at A times weak axis y at B. connected=True: pair-and-link meter (terms
    interfere when their flux difference equals the charge difference at A); False: the seam unread."""
    T = [[KR.zero] * 3 for _ in range(3)]
    for a1, b1, f1, amp1, c1 in terms:
        for a2, b2, f2, amp2, c2 in terms:
            if c1 != c2:
                continue
            if connected and f1 - f2 != C.CHARGE_THIRDS[a1] - C.CHARGE_THIRDS[a2]:
                continue
            if not connected and f1 != f2:
                continue
            w = amp1.conj() * amp2
            for x in range(3):
                for y in range(3):
                    T[x][y] = T[x][y] + (w * PAULI2[x][a1 - UP][a2 - UP] * PAULI2[y][b1 - UP][b2 - UP]).re
    return T


def documented_meter_values():
    """ELECTRIC_READERS.md: at birth the meter on both stocks and their link gives opposite signs on all three
    axes; with the seam unread the pair reads opposite signs with probabilities 1/2, 1/2 and 1 on X, Y, Z."""
    out = {}
    for orientation in ("DV", "VD"):
        connected, unread = pair_table(birth(orientation), True), pair_table(birth(orientation), False)
        assert all(connected[x][y] == (-KR.one if x == y else KR.zero) for x in range(3) for y in range(3))
        assert all(unread[x][y] == (-KR.one if x == y == 2 else KR.zero) for x in range(3) for y in range(3))
        assert all(unread[x][y] == terminal_table(birth(orientation))[x][y] for x in range(3) for y in range(3))
        out[orientation] = {"P_opposite_signs_X_Y_Z_pair_and_link_meter": ["1", "1", "1"],
                            "P_opposite_signs_X_Y_Z_seam_unread": ["1/2", "1/2", "1"]}
    return out


def axis_signs(weak):
    """Images of the weak axes X, Y, Z under the code map X K: each is plus or minus the same axis."""
    signs = []
    for pauli in PAULI2:
        image = C.mm(weak, C.mm(C.mconj(pauli), C.dag(weak)))
        if C.meq(image, pauli):
            signs.append(1)
        else:
            assert C.meq(image, C.mscale(-1, pauli))
            signs.append(-1)
    return signs


def verify_half_turn(g):
    """The unitary code map of the half turn about the electric axis: X = diag(1, 1, -1) (+) diag(1, -1)."""
    X = C.block(C.mat([[1, 0, 0], [0, 1, 0], [0, 0, -1]]), C.mat([[1, 0], [0, -1]]))
    return all(C.meq(C.mm(X, C.generator(p)), C.mm(C.generator(g[p]), X)) for p in range(12))


def turn_images(name, proj=None, angle="pi/6"):
    """Image of the turn pulse(p, t) under the antiunitary code map X K, port by port: number of ports where it
    is the turn of exposure -t at g(p), and number of ports where it is the turn of exposure t at g(p)."""
    g, colour, weak = CODE_MAP[name]
    X = C.block(colour, weak)
    reversed_sense = same_sense = 0
    for p in range(12):
        image = C.mm(X, C.mm(C.mconj(C.block(*C.pulse(p, angle, proj))), C.dag(X)))
        reversed_sense += C.meq(image, C.block(*C.pulse(g[p], "-" + angle, proj)))
        same_sense += C.meq(image, C.block(*C.pulse(g[p], angle, proj)))
    return reversed_sense, same_sense


def reverse(word):
    return tuple((p, -s) for p, s in word)


def tables_for(orientation, proj=None, angle="pi/6"):
    """Terminal tables of the native preparation, keyed by trial word: the 157 registered trials and the 132
    ordered pairs with both exposures reversed. The registered menu books ordered pairs with positive exposures
    only, so the reflected copy of an ordered pair lies outside it."""
    terms = birth(orientation)
    words = [tuple(word) for word in MENU] + [reverse(word) for word in MENU[25:]]
    return {word: terminal_table(booked_return(terms, weak_turn(word, proj, angle))) for word in words}


def arm(T, word, g, signs, keep_exposure):
    """Terminal table that the reflected apparatus reads on the trial `word`: every port label p is g(p), every
    weak axis is its image under the code map (signs), and every exposure is reversed (mirror arm) or kept
    (same-exposure arm)."""
    image = T[tuple((g[p], s if keep_exposure else -s) for p, s in word)]
    return [[signs[x] * signs[y] * image[x][y] for y in range(3)] for x in range(3)]


def differences(T, g, signs, keep_exposure):
    """Native table minus the table of the reflected apparatus, for the 157 registered trials."""
    out = []
    for word in map(tuple, MENU):
        other = arm(T, word, g, signs, keep_exposure)
        out.append([[T[word][x][y] - other[x][y] for y in range(3)] for x in range(3)])
    return out


def inverse_identity(T, g, signs):
    """Whether the same-exposure arm equals the native arm with every turn inverted, on all 156 turn trials."""
    return all(arm(T, word, g, signs, True)[x][y] == T[reverse(word)][x][y]
               for word in map(tuple, MENU[1:]) for x in range(3) for y in range(3))


def summarize(D):
    out = {}
    for label, idx in GROUPS.items():
        entries = [(abs(fl(D[i][x][y])), i, x, y) for i in idx for x in range(3) for y in range(3) if D[i][x][y]]
        by_axis = {}
        for _, i, x, y in entries:
            by_axis[AXES[x] + AXES[y]] = by_axis.get(AXES[x] + AXES[y], 0) + 1
        out[label] = {"trials": len(idx), "trials_with_a_difference": len({i for _, i, _, _ in entries}),
                      "entries_that_differ": len(entries), "by_axis_pair": by_axis,
                      "largest_difference": max((e[0] for e in entries), default=0.0)}
    return out


def count(D):
    """Trials with a difference among the 157 and table entries that differ."""
    return {"trials_with_a_difference_of_157": sum(1 for M in D if any(v for row in M for v in row)),
            "entries_that_differ": sum(1 for M in D for row in M for v in row if v)}


def both_arms(T, g, signs):
    return {"mirror_arm": count(differences(T, g, signs, False)),
            "same_exposure_arm": count(differences(T, g, signs, True))}


# ------------------------------------------------------------------ part 4: controls

def port_differences(D, frame):
    """Difference of the correlation of port-frame analyzer q (turned half) with r (held half): w_q^T D w_r."""
    out = {}
    for q in range(12):
        for r in range(12):
            out[(q, r)] = sum((frame[q][x] * D[x][y] * frame[r][y] for x in range(3) for y in range(3)), KR.zero)
    return out


def sign_table(first, second):
    counts = {"reversed": 0, "kept": 0, "zero_in_both": 0, "zero_in_one": 0, "exact_negative": 0}
    for key in first:
        a, b = first[key], second[key]
        if not a and not b:
            counts["zero_in_both"] += 1
        elif not a or not b:
            counts["zero_in_one"] += 1
        else:
            counts["reversed" if (fl(a) > 0) != (fl(b) > 0) else "kept"] += 1
            counts["exact_negative"] += a == -b
    return counts


def face_orientations():
    """The 20 faces of the cell (triples of mutually joined ports): on how many of them the triple of frame
    vectors has the same orientation in the slow frame and in its Galois conjugate."""
    seams = {tuple(sorted(e)) for e in C.CELL_SEAMS}
    faces = [f for f in combinations(range(12), 3) if all(pair in seams for pair in combinations(f, 2))]
    assert len(faces) == 20

    def positive(frame, f):
        return bool(sp.expand(sp.Matrix.hstack(*(frame[:, p] for p in f)).det()) > 0)
    return len(faces), sum(1 for f in faces if positive(C.V_SYM, f) == positive(C.W_SYM, f))


def static_differences(terms_native, terms_mirror, native, mirror, pairs):
    """Entries compared and entries that differ, per reader, for analyzer pairs (a, b) of two analyzer lists."""
    row = {}
    for mode in ("sharp", "matter", "connected"):
        n = d = 0
        largest = 0.0
        for a, b in pairs:
            la = joint_law(terms_native, native[a], native[b], mode)
            lb = joint_law(terms_mirror, mirror[a], mirror[b], mode)
            nn, dd = compare(la, lb)
            n += nn
            d += dd
            if dd:
                largest = max(largest, max(abs(fl(la.get(k, KR.zero) - lb.get(k, KR.zero)))
                                           for k in set(la) | set(lb)))
        row[mode] = {"entries": n, "entries_that_differ": d, "largest_difference": largest}
    return row


def main():
    result = {**C.header([C.LAW, C.STRICT_WRITE, C.CARRIER, C.FRAMES, C.PULSE_SOURCE, C.SPEC,
                          "model/candidate_laws/reciprocal_seam/coupled/electric_audit.py"]),
              "preparations": PREPARATIONS,
              "readers": {"sharp": "the seam flux is read", "matter": "the seam is unread",
                          "connected": "pair-and-link meter, as modelled by this test"}}
    # ---- part 1
    static = {}
    for name in CODE_MAP:
        report, menu, native, mirror = static_record(name)
        static[name] = report
        if name == "mirror x":
            static["named_readings_mirror_x"] = named_static(menu, native, mirror, CODE_MAP[name][0])
    static["entries_compared_in_all"] = sum(row[k] for name in CODE_MAP for row in static[name]["comparisons"]
                                            for k in ("ends_kept_entries", "ends_exchanged_entries"))
    static["entries_that_differ_in_all"] = sum(
        row[k] for name in CODE_MAP for row in static[name]["comparisons"]
        for k in ("ends_kept_entries_that_differ", "ends_exchanged_entries_that_differ"))
    result["1_static_record"] = static
    result["1_documented_meter_values_reproduced"] = documented_meter_values()
    gx, colour_x, weak_x = CODE_MAP["mirror x"]
    menu = analyzer_menu()
    nat = [{lam: weak_block(P) for lam, P in spectral(B).items()} for _, B in menu]
    mir = [{lam: weak_block(P) for lam, P in spectral(reflect(B, colour_x, weak_x)).items()} for _, B in menu]
    result["1_tables_float"] = {
        "analyzers": [label for label, _ in menu], "outcomes": list(OUTCOMES), "levels": ["upper", "lower"],
        "single_owner_native": [[[fl(nat[a][lam][m][m].re) for m in (0, 1)] for lam in OUTCOMES] for a in range(36)],
        "single_owner_mirror_x": [[[fl(mir[a][lam][m][m].re) for m in (0, 1)] for lam in OUTCOMES] for a in range(36)],
        "connected_both_weak_lines_port_frame_p_at_A_q_at_B": [
            [fl(sum((v for (c, lam, mu), v in joint_law(birth("DV"), nat[24 + p], nat[24 + q], "connected").items()
                     if lam == -1 and mu == -1), KR.zero)) for q in range(12)] for p in range(12)]}
    # ---- part 2
    result["2_reflections_without_code_map"] = part2()
    # ---- part 3
    tables = {o: tables_for(o) for o in PREPARATIONS}
    turns, signs_of = {}, {}
    for name, (g, colour, weak) in CODE_MAP.items():
        signs = signs_of[name] = axis_signs(weak)
        reversed_sense, same_sense = turn_images(name)
        entry = {"port_map": list(g), "reflected_weak_axes_X_Y_Z": signs,
                 "ports_where_the_code_map_takes_the_turn_to_the_opposite_exposure_at_the_reflected_port":
                     reversed_sense,
                 "ports_where_the_code_map_takes_the_turn_to_the_same_exposure_at_the_reflected_port": same_sense}
        for o in PREPARATIONS:
            entry[o] = {"mirror_arm": summarize(differences(tables[o], g, signs, False)),
                        "same_exposure_arm": summarize(differences(tables[o], g, signs, True)),
                        "same_exposure_arm_equals_native_arm_with_every_turn_inverted":
                            inverse_identity(tables[o], g, signs)}
        turns[name] = entry
    result["3_turn_records"] = {
        "exposure": "pi/6", "trials": {label: len(idx) for label, idx in GROUPS.items()},
        "mirror_arm": "port labels, weak axes and the sense of every turn reflected",
        "same_exposure_arm": "port labels and weak axes reflected, the exposure sign kept", **turns}
    result["3_terminal_tables_float"] = {
        "menu": [[list(e) for e in word] for word in MENU],
        "tables": {o: [[[fl(v) for v in row] for row in tables[o][tuple(word)]] for word in MENU]
                   for o in PREPARATIONS}}
    # named reading (mirror x, double at A): one turn at B's port 1
    T, g, signs = tables["DV"], MIRROR_X, signs_of["mirror x"]
    word, (x, y) = ((1, 1),), (2, 1)
    assert signs[x] * signs[y] == 1
    nat = (1 + T[word][x][y]) / 2
    mir = (1 + arm(T, word, g, signs, False)[x][y]) / 2
    same = (1 + arm(T, word, g, signs, True)[x][y]) / 2
    result["3_named_turn_reading"] = {
        "preparation": PREPARATIONS["DV"], "mirror": "mirror x",
        "analyzers": f"A reads weak axis {AXES[x]} on the returned half, B reads weak axis {AXES[y]} on the held "
                     "half, seam unread",
        "outcome": "the two readings have equal signs",
        "native_arm": {"turn": "exposure pi/6 at B's port 1", "probability": C.show(nat), "float": fl(nat)},
        "mirror_arm": {"turn": f"exposure -pi/6 at B's port {g[1]}", "probability": C.show(mir), "float": fl(mir)},
        "same_exposure_arm": {"turn": f"exposure pi/6 at B's port {g[1]}", "probability": C.show(same),
                              "float": fl(same)}}
    # ---- part 4
    controls = {}
    # C0: a proper relabelling that keeps the electric heights (half turn about the electric axis, unitary code
    # map with weak block diag(1, -1): X -> -X, Y -> -Y, Z -> Z) must give zero difference on every trial; a
    # rotation keeps the sense of a turn
    half, s0 = C.HALF_TURN_Z, (-1, -1, 1)
    assert verify_half_turn(half)
    controls["C0_proper_half_turn_about_the_electric_axis"] = {
        "trials": len(MENU), "entries": 9 * len(MENU),
        "entries_that_differ": sum(1 for D0 in differences(T, half, s0, True) for row in D0 for v in row if v)}
    # C1: a turn of dwell pi equals its own inverse, so both arms must read the native tables
    tables_pi = {o: tables_for(o, angle="pi") for o in PREPARATIONS}
    controls["C1_dwell_pi"] = {name: {o: both_arms(tables_pi[o], CODE_MAP[name][0], signs_of[name])
                                      for o in PREPARATIONS} for name in CODE_MAP}
    # weakened mirror arms, which the comparison has to resolve
    weakened = {}
    for name, (g, _, _) in CODE_MAP.items():
        shuffled = [{1: 2, 2: 1}.get(q, q) for q in g]
        weakened[name] = {
            "weak_axes_left_unreflected": count(differences(T, g, (1, 1, 1), False)),
            "ports_1_and_2_exchanged_after_the_reflection": count(differences(T, shuffled, signs_of[name], False))}
    controls["weakened_mirror_arms_double_at_A"] = weakened
    # C2 planted phase between the two weak terms of the strict write, the same in both arms
    planted = {}
    for label, phase in (("chi = pi/6", Cx(C.T3 / 2, KR.one / 2)), ("chi = pi/2", Cx(0, 1))):
        gx, colour, weak = CODE_MAP["mirror x"]
        menu = analyzer_menu()
        native = [{lam: weak_block(P) for lam, P in spectral(B).items()} for _, B in menu]
        mirror = [{lam: weak_block(P) for lam, P in spectral(reflect(B, colour, weak)).items()} for _, B in menu]
        terms = birth("DV", phase=phase)
        BANK.terms["DV " + label] = terms
        un, um = [BANK.add(b) for b in native], [BANK.add(b) for b in mirror]
        row = {}
        for mode in ("sharp", "matter", "connected"):
            n = d = 0
            largest = 0.0
            for a in range(36):
                for b in range(36):
                    la = BANK.law("DV " + label, mode, un[a], un[b])
                    lb = BANK.law("DV " + label, mode, um[a], um[b])
                    nn, dd = compare(la, lb)
                    n += nn
                    d += dd
                    if dd:
                        largest = max(largest, max(abs(fl(la.get(k, KR.zero) - lb.get(k, KR.zero)))
                                                   for k in set(la) | set(lb)))
            row[mode] = {"entries": n, "entries_that_differ": d, "largest_difference": largest}
        # named: port-frame 1 at A, port-frame 4 at B, both weak lines click
        la = joint_law(terms, native[24 + 1], native[24 + 4], "connected")
        lb = joint_law(terms, mirror[24 + 1], mirror[24 + 4], "connected")
        both = lambda law: sum((v for (c, lam, mu), v in law.items() if lam == -1 and mu == -1), KR.zero)
        row["named"] = {"reader": "pair-and-link meter", "native": "port-frame 1 at A and 4 at B, both weak lines",
                        "mirror": f"port-frame {gx[1]} at A and {gx[4]} at B, both weak lines",
                        "native_probability": C.show(both(la)), "native_float": fl(both(la)),
                        "mirror_probability": C.show(both(lb)), "mirror_float": fl(both(lb))}
        planted[label] = row
    controls["C2_planted_phase"] = planted
    # C2 planted twist of A's half about its mouth axis (port 3, which mirror x fixes), in place, no flux update:
    # with the same sense in both arms, and with the twist of the mirror arm reflected
    gx, colour, weak = CODE_MAP["mirror x"]
    assert gx[3] == 3

    def twisted(angle):
        twist = C.pulse(3, angle)[1]
        terms = []
        for a, b, f, amp, collar in birth("DV"):
            for k in (0, 1):
                if not twist[k][a - UP].is_zero():
                    terms.append((UP + k, b, f, amp * twist[k][a - UP], collar))
        return terms
    port_native = [{lam: weak_block(P) for lam, P in spectral(C.generator(p)).items()} for p in range(12)]
    port_mirror = [{lam: weak_block(P) for lam, P in spectral(C.generator(gx[p])).items()} for p in range(12)]
    pairs = [(p, q) for p in range(12) for q in range(12)]
    one = lambda terms, blocks, p: sum(
        (v for (c, f, lam, mu), v in joint_law(terms, blocks[p], blocks[0], "sharp").items()
         if f == 3 and lam == -1), KR.zero) * 2
    twist = {}
    for label, angle in (("same_sense_in_both_arms", "pi/6"), ("twist_of_the_mirror_arm_reflected", "-pi/6")):
        row = static_differences(twisted("pi/6"), twisted(angle), port_native, port_mirror, pairs)
        a, b = one(twisted("pi/6"), port_native, 1), one(twisted(angle), port_mirror, 1)
        row["named"] = {"reader": "sharp flux, A's port-frame analyzer after the seam read +e",
                        "native": "port-frame 1, weak line", "mirror": f"port-frame {gx[1]}, weak line",
                        "native_probability": C.show(a), "native_float": fl(a),
                        "mirror_probability": C.show(b), "mirror_float": fl(b)}
        twist[label] = row
    controls["C2_planted_twist_about_mouth_axis_pi_over_6"] = twist
    # C3 the law with exchanged frames and the law with conjugate projectors: both arms on the 157 trials, and
    # the sign of the port-labelled differences of the same-exposure arm against the registered law
    exchanged = C.law_frames(exchange=True)
    conjugate = C.law_frames(conjugate=True)
    changed = {"exchanged_frames": tables_for("DV", proj=exchanged),
               "conjugate_projectors": tables_for("DV", proj=conjugate)}
    c3 = {"preparation": PREPARATIONS["DV"]}
    faces, agree = face_orientations()
    c3["faces_of_the_cell"] = faces
    c3["faces_with_the_same_orientation_in_the_two_frames"] = agree
    for label, proj in (("exchanged_frames", exchanged), ("conjugate_projectors", conjugate)):
        c3[label] = {}
        for name, (g, colour, weak) in CODE_MAP.items():
            assert verify_code_map(g, colour, weak, proj)
            c3[label][name] = both_arms(changed[label], g, signs_of[name])
    D_reg = differences(T, MIRROR_X, signs_of["mirror x"], True)
    D_exc = differences(changed["exchanged_frames"], MIRROR_X, signs_of["mirror x"], True)
    D_con = differences(changed["conjugate_projectors"], MIRROR_X, signs_of["mirror x"], True)
    conj_frame = [[v[0], -v[1], v[2]] for v in WHAT]          # port axes of the law with conjugate projectors
    signs_c3 = {}
    for label, idx in (("single turns", range(1, 25)), ("ordered pairs", range(25, 157))):
        reg, exc, con = {}, {}, {}
        for i in idx:
            for key, value in port_differences(D_reg[i], WHAT).items():
                reg[(i, *key)] = value
            for key, value in port_differences(D_exc[i], VHAT).items():
                exc[(i, *key)] = value
            for key, value in port_differences(D_con[i], conj_frame).items():
                con[(i, *key)] = value
        signs_c3[label] = {"port_labelled_settings": len(reg),
                           "registered_law_settings_with_a_difference": sum(1 for v in reg.values() if v),
                           "exchanged_frames_against_registered": sign_table(reg, exc),
                           "conjugate_projectors_against_registered": sign_table(reg, con)}
    i1 = MENU.index([(1, 1)])
    signs_c3["named"] = {
        "setting": "turn at B's port 1, A reads Z, B reads Y: native correlation minus that of the same-exposure arm",
        "registered_law": C.show(D_reg[i1][2][1]), "registered_float": fl(D_reg[i1][2][1]),
        "exchanged_frames": C.show(D_exc[i1][2][1]), "exchanged_float": fl(D_exc[i1][2][1])}
    c3["same_exposure_arm_mirror_x_signs_of_the_port_labelled_differences"] = signs_c3
    controls["C3_changed_laws"] = c3
    result["4_controls"] = controls
    C.write("outcome-law.json", result)
    print(C.compact({k: v for k, v in result.items()
                     if k not in ("inputs_sha256", "3_terminal_tables_float", "1_tables_float")}))


if __name__ == "__main__":
    main()
