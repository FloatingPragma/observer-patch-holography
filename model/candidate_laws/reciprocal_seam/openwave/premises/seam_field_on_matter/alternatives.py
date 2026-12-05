"""Exact bookkeeping of alternatives for the test "the seam field acts on charged matter".

Every material operation below calls the registered functions of
model/candidate_laws/reciprocal_seam/electric.py: repair_terms (strict and quiet repair), swap_term (booked full
exchange) and ElectricField.step (source-free face step and its inverse). This module only keeps the list of
alternatives: one Limb per term, with its amplitude, sharp stocks, collar records and its own sharp field word.

The registered face step updates one sharp word. Applying it to every term of a list and leaving each amplitude
unchanged is the coherent extension that the research record declares (openwave/row_04/released_phase.py:
"Unit-amplitude permutation of each exact electric and magnetic basis word").
"""
import copy
import os
import sys
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

import sympy as sp  # noqa: E402

from model.candidate_laws.reciprocal_seam.electric import ElectricField, repair_terms, swap_term  # noqa: E402
from model.executable_model.carrier import CELL_SEAMS  # noqa: E402

VACANT, WEAK_UP, WEAK_DOWN, DOUBLE = 0, 4, 5, 6
H = F(1, 3)


# ---------------------------------------------------------------- charts

class Chart:
    """Ports, oriented seams (a < b) and oriented faces of a declared field chart."""

    def __init__(self, ports, edges, faces):
        self.ports = tuple(ports)
        self.edges = tuple(tuple(sorted(e)) for e in edges)
        self.faces = tuple(tuple(f) for f in faces)
        self.eindex = {e: i for i, e in enumerate(self.edges)}
        self.findex = {f: i for i, f in enumerate(self.faces)}

    def field(self, initial=None):
        return ElectricField(self.edges, initial or {}, faces=self.faces)

    def loop_word(self, cycle, value):
        """Seam word with `value` on every seam of the oriented closed route."""
        word = {}
        for a, b in zip(cycle, cycle[1:] + cycle[:1]):
            e = tuple(sorted((a, b)))
            word[e] = word.get(e, 0) + (value if a < b else -value)
        return word

    def curl_matrix(self):
        """C[seam][face]: oriented contribution of a face value to a seam (notation of the specification)."""
        C = [[0] * len(self.faces) for _ in self.edges]
        for j, face in enumerate(self.faces):
            for a, b in zip(face, face[1:] + face[:1]):
                C[self.eindex[tuple(sorted((a, b)))]][j] += 1 if a < b else -1
        return C

    def divergence_matrix(self):
        D = {p: [0] * len(self.edges) for p in self.ports}
        for j, (a, b) in enumerate(self.edges):
            D[a][j], D[b][j] = 1, -1
        return D


def cell_chart():
    edges = tuple(CELL_SEAMS)
    faces = [v for v in combinations(range(12), 3) if all(e in edges for e in combinations(v, 2))]
    assert len(edges) == 30 and len(faces) == 20
    return Chart(range(12), edges, faces)


# ---------------------------------------------------------------- field words

def clone(field):
    new = copy.copy(field)
    new._flux = dict(field._flux)
    new._magnetic = dict(field._magnetic)
    return new


def word(chart, field):
    return (tuple(field.read(a, b) for a, b in chart.edges),
            tuple(field._magnetic[face] for face in chart.faces))


def install(chart, field, dE=None, dB=None):
    """Translate a sharp field word. Face values are written directly, a declaration of this test: the
    registered constructor takes seam values only and starts every face blank."""
    for e, value in (dE or {}).items():
        field._put(e[0], e[1], field.read(e[0], e[1]) + value)
    for face, value in (dB or {}).items():
        field._magnetic[face] = field._magnetic[face] + value
    return field


def sub(u, v):
    return tuple(tuple(x - y for x, y in zip(a, b, strict=True)) for a, b in zip(u, v, strict=True))


def is_zero(w):
    return not any(w[0]) and not any(w[1])


# ---------------------------------------------------------------- alternatives

class Limb:
    __slots__ = ("amp", "stocks", "collars", "field", "ctrl")

    def __init__(self, amp, stocks, collars, field, ctrl=None):
        self.amp, self.stocks, self.collars, self.field, self.ctrl = amp, stocks, collars, field, ctrl

    def matter(self):
        return (self.ctrl, tuple(sorted(self.stocks.items())), self.collars)


def start(chart, stocks, field, ctrl=None, amp=1):
    return [Limb(sp.Integer(amp) if isinstance(amp, int) else amp, dict(stocks), (), field, ctrl)]


def _link_phase(alpha, a, b, shift):
    """Planted control only: a phase exp(i * alpha(a,b) * shift) per traversed seam, with shift the oriented
    flux change (thirds) that the law itself writes."""
    if not alpha or not shift:
        return 1
    e = tuple(sorted((a, b)))
    value = alpha.get(e, 0)
    if not value:
        return 1
    signed = value if (a, b) == e else -value
    return sp.exp(sp.I * signed * shift)


def op_repair(state, a, b, alpha=None, when=None):
    """Registered strict or quiet repair of the pair (a, b) on every alternative."""
    out = []
    for L in state:
        if when is not None and not when(L):
            out.append(L)
            continue
        prior = L.field.read(a, b)
        for t in repair_terms(L.stocks[a], L.stocks[b], prior):
            f = clone(L.field)
            f.apply_term(a, b, t)
            st = dict(L.stocks)
            st[a], st[b] = t.left, t.right
            col = L.collars + (((a, b), t.collar),) if t.collar is not None else L.collars
            amp = L.amp * t.amplitude * _link_phase(alpha, a, b, t.flux - t.prior_flux)
            out.append(Limb(amp, st, col, f, L.ctrl))
    return out


def op_swap(state, a, b, alpha=None, when=None):
    """Registered booked full exchange on (a, b). `when` restricts it to chosen alternatives (a commissioned
    controlled booking, used by the path-meter designs)."""
    out = []
    for L in state:
        if when is not None and not when(L):
            out.append(L)
            continue
        t = swap_term(L.stocks[a], L.stocks[b], L.field.read(a, b))
        f = clone(L.field)
        f.apply_term(a, b, t)
        st = dict(L.stocks)
        st[a], st[b] = t.left, t.right
        amp = L.amp * t.amplitude * _link_phase(alpha, a, b, t.flux - t.prior_flux)
        out.append(Limb(amp, st, L.collars, f, L.ctrl))
    return out


def op_step(state, n=1, inverse=False, when=None, phase=None):
    """Registered source-free face step on the sharp word of every alternative, amplitude unchanged (the
    declared coherent extension at unit weight). Two options serve controls only and lie outside the
    translation statement. `when` restricts the step to chosen alternatives, a controlled face step. `phase`
    plants a word phase: phase(field) returns a real exponent x of the word before the step and the amplitude is
    multiplied by exp(i x), a changed weight that is no part of the specification."""
    assert phase is None or not inverse
    for _ in range(n):
        for L in state:
            if when is None or when(L):
                if phase is not None:
                    L.amp = L.amp * sp.exp(sp.I * phase(L.field))
                L.field.step(H, inverse=inverse)
    return state


# ---------------------------------------------------------------- readers

def _abs2(z):
    z = sp.sympify(z)
    return sp.simplify(sp.expand_complex(z * sp.conjugate(z)))


def interfere(chart, state, index_of, sign, shift=None, mask=None):
    """Two-alternative recombining reader.

    index_of(limb) -> (0 or 1, retained matter key) or None for an outcome outside the pair.
    Every register that the reader does not control is unread: alternatives interfere only when their collars,
    remaining stocks and field words agree there. With a programmed `shift` (word of alternative 0 minus word of
    alternative 1) the reader exchanges the alternatives while translating the seam and face registers in `mask`
    by that shift. Returns the probability of the outcome with relative sign `sign` (+1 or -1)."""
    groups, outside = {}, 0
    for L in state:
        tagged = index_of(L)
        if tagged is None:
            outside += _abs2(L.amp)
            continue
        idx, rest = tagged
        E, B = word(chart, L.field)
        if shift is not None and idx == 0:
            dE, dB = shift
            mE, mB = mask if mask is not None else (range(len(E)), range(len(B)))
            mE, mB = set(mE), set(mB)
            E = tuple(x - dE[i] if i in mE else x for i, x in enumerate(E))
            B = tuple(x - dB[i] if i in mB else x for i, x in enumerate(B))
        column = groups.setdefault((L.collars, rest, E, B), [0, 0])
        column[idx] += L.amp
    total = sum(_abs2(c[0] + sign * c[1]) for c in groups.values()) / 2
    return sp.simplify(total), outside


def pair_index(a, b):
    """Native weak-pair alternatives on ports (a, b): 0 = (upper, lower), 1 = (lower, upper)."""
    def index_of(L):
        s = (L.stocks[a], L.stocks[b])
        rest = tuple(v for p, v in sorted(L.stocks.items()) if p not in (a, b))
        if s == (WEAK_UP, WEAK_DOWN):
            return 0, rest
        if s == (WEAK_DOWN, WEAK_UP):
            return 1, rest
        return None
    return index_of


def ctrl_index(L):
    """Path-meter alternatives: 0 = reference, 1 = transported."""
    return L.ctrl, tuple(sorted(L.stocks.items()))


def branch_shift(chart, state, index_of):
    """Word of alternative 0 minus word of alternative 1 on a calibration run. It must be the same for every
    collar term."""
    words = {}
    for L in state:
        idx, _ = index_of(L)
        words.setdefault((L.collars, idx), word(chart, L.field))
    shifts = {sub(words[c, 0], words[c, 1]) for c, i in words if i == 0}
    assert len(shifts) == 1, "collar-dependent field difference"
    return shifts.pop()


def coincidences(chart, state):
    """Which terms share one field word (this fixes every reduced matter record)."""
    words = [word(chart, L.field) for L in state]
    first = {}
    return [first.setdefault(w, i) for i, w in enumerate(words)]
