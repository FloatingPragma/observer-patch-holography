"""Third recomputation of the test, written from the text of the specification and of the Collider's guide.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/independent_check.py

Apart from the writer of result files it shares no code with the other scripts of this folder, and it does not
call the registered electric.py on its main path. The law is written out here from the specification (Electric
seams) and from ENGINE.md of the Large Defect Collider (Electric Reciprocal Seam operations):
  charges in thirds of e: (0, 1, 1, 1, 0, -3, -3);
  strict repair of (double, vacancy) or (vacancy, double): two collar coins, each with (upper, lower) at
    amplitude +1/2 and (lower, upper) at amplitude -1/2;
  every term shifts the oriented seam by the charge that enters its first owner;
  booked full exchange: stocks swapped, amplitude 1, same shift rule;
  face step: B' = B - h C^T E, then E' = E + h C B', h = 1/3, on the sharp word of every term.
It recomputes the designs D1 and D2 on the cell with the planted controls, the delayed crossing on one face-free
seam at unit weight and under a quadratic word phase of either sign, the three seam-register experiments E1, E2,
E3 with their variants (two different singles, a sharp reading of the seam between two births, a quadratic word
phase between two births), and D2 under three quadratic word phases applied to the amplitudes. The last block
compares these primitives with the registered functions. Writes independent-check.json beside this file.
"""
import cmath
import math
import os
import random
import sys
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

from result_file import CARRIER, LAW, STRICT_WRITE, header, write  # noqa: E402

CHECK_SEED = 77
Q = (0, 1, 1, 1, 0, -3, -3)
VAC, UP, DOWN, DBL = 0, 4, 5, 6
H = F(1, 3)
CELL_SEAMS = (
    (0, 1), (0, 5), (0, 7), (0, 10), (0, 11), (1, 5), (1, 7), (1, 8), (1, 9), (2, 3),
    (2, 4), (2, 6), (2, 10), (2, 11), (3, 4), (3, 6), (3, 8), (3, 9), (4, 5), (4, 9),
    (4, 11), (5, 9), (5, 11), (6, 7), (6, 8), (6, 10), (7, 8), (7, 10), (8, 9), (10, 11),
)


class Chart:
    def __init__(self, ports, seams, faces):
        self.ports = tuple(ports)
        self.seams = tuple(tuple(sorted(s)) for s in seams)
        self.index = {s: i for i, s in enumerate(self.seams)}
        self.faces = tuple(tuple(f) for f in faces)
        self.rims = []
        for f in self.faces:
            rim = []
            for a, b in zip(f, f[1:] + f[:1]):
                rim.append((self.index[tuple(sorted((a, b)))], 1 if a < b else -1))
            self.rims.append(tuple(rim))

    def seam(self, a, b):
        """(index, sign): sign +1 when a < b."""
        return self.index[tuple(sorted((a, b)))], (1 if a < b else -1)

    def step(self, E, B, inverse=False):
        E, B = list(E), list(B)
        if not inverse:
            for j, rim in enumerate(self.rims):
                B[j] = B[j] - H * sum(s * E[i] for i, s in rim)
            for j, rim in enumerate(self.rims):
                for i, s in rim:
                    E[i] = E[i] + H * s * B[j]
        else:
            for j, rim in enumerate(self.rims):
                for i, s in rim:
                    E[i] = E[i] - H * s * B[j]
            for j, rim in enumerate(self.rims):
                B[j] = B[j] + H * sum(s * E[i] for i, s in rim)
        return tuple(E), tuple(B)


def cell_chart():
    seams = set(CELL_SEAMS)
    faces = [t for t in combinations(range(12), 3) if all(p in seams for p in combinations(t, 2))]
    assert len(faces) == 20
    return Chart(range(12), CELL_SEAMS, faces)


# A term is (amplitude, matter tuple, tags tuple, E tuple, B tuple).

def exchange(chart, state, a, b, when=None, link_phase=None):
    out = []
    for amp, m, tags, E, B in state:
        if when is not None and not when(tags):
            out.append((amp, m, tags, E, B))
            continue
        shift = Q[m[b]] - Q[m[a]]                 # charge entering a
        i, s = chart.seam(a, b)
        E2 = list(E)
        E2[i] += s * shift
        m2 = list(m)
        m2[a], m2[b] = m[b], m[a]
        if link_phase is not None and shift:
            amp = amp * cmath.exp(1j * link_phase(a, b) * shift)
        out.append((amp, tuple(m2), tags, tuple(E2), B))
    return out


def repair(chart, state, a, b):
    out = []
    for amp, m, tags, E, B in state:
        if (m[a], m[b]) not in ((DBL, VAC), (VAC, DBL)):
            out.append((amp, m, tags, E, B))
            continue
        contrast = 2 if m[a] == DBL else -2
        i, s = chart.seam(a, b)
        for coin in (0, 1):
            for new_a, new_b, factor in ((UP, DOWN, F(1, 2)), (DOWN, UP, F(-1, 2))):
                shift = Q[new_a] - Q[m[a]]
                E2 = list(E)
                E2[i] += s * shift
                m2 = list(m)
                m2[a], m2[b] = new_a, new_b
                out.append((amp * factor, tuple(m2), tags + (("collar", a, b, coin, contrast),), tuple(E2), B))
    return out


def wait(chart, state, n=1, inverse=False, weight=None, g=None):
    """Face step on every term. With `weight`, the amplitude is multiplied by
    exp(i g weight(E, B, E', B')), a planted word phase."""
    for _ in range(n):
        new = []
        for amp, m, tags, E, B in state:
            E2, B2 = chart.step(E, B, inverse)
            if weight is not None:
                amp = amp * cmath.exp(1j * g * float(weight(E, B, E2, B2)))
            new.append((amp, m, tags, E2, B2))
        state = new
    return state


def reading(state, index_of, sign, shift=None, quadrature=False):
    """Recombining reader. index_of(term) -> (0 or 1, key of everything else that the reader
    leaves alone). Unread registers must agree for two terms to interfere. With `shift`
    (word of alternative 0 minus word of alternative 1) the reader translates the field
    registers of alternative 0 before the comparison."""
    groups = {}
    norm = 0
    for amp, m, tags, E, B in state:
        idx, rest = index_of(m, tags)
        if shift is not None and idx == 0:
            E = tuple(x - d for x, d in zip(E, shift[0]))
            B = tuple(x - d for x, d in zip(B, shift[1]))
        if quadrature and idx == 1:
            amp = amp * 1j
        col = groups.setdefault((rest, E, B), [0, 0])
        col[idx] += amp
        norm += abs(amp) ** 2
    total = sum(abs(c[0] + sign * c[1]) ** 2 for c in groups.values()) / 2
    return total / norm


def ctrl_index(m, tags):
    c = dict(t for t in tags if t[0] == "ctrl")["ctrl"]
    return c, (m, tuple(t for t in tags if t[0] != "ctrl"))


def pair_index(a, b):
    def index_of(m, tags):
        s = (m[a], m[b])
        rest = (tuple(v for p, v in enumerate(m) if p not in (a, b)), tags)
        assert s in ((UP, DOWN), (DOWN, UP))
        return (0 if s == (UP, DOWN) else 1), rest
    return index_of


def word_difference(state, index_of):
    words = {}
    for amp, m, tags, E, B in state:
        idx, rest = index_of(m, tags)
        words.setdefault((idx, tuple(t for t in rest[1] if t[0] == "collar") if isinstance(rest[1], tuple) else None), (E, B))
    out = set()
    for (idx, col), (E, B) in words.items():
        if idx == 0:
            E1, B1 = words[(1, col)]
            out.add((tuple(x - y for x, y in zip(E, E1)), tuple(x - y for x, y in zip(B, B1))))
    assert len(out) == 1
    return out.pop()


def show(x):
    return str(x) if isinstance(x, (F, int)) else repr(round(x, 15))


def exact(x):
    """Probabilities of the exact runs are dyadic rationals; return them as fractions."""
    if isinstance(x, (F, int)):
        return str(F(x))
    return str(F(x).limit_denominator(1 << 20)) if abs(x - float(F(x).limit_denominator(1 << 20))) < 1e-13 else repr(x)


out = {**header([LAW, STRICT_WRITE, CARRIER]), "check_seed": CHECK_SEED}
cell = cell_chart()
nE, nF = len(cell.seams), len(cell.faces)
FACE = (0, 1, 7)
fi = cell.faces.index(FACE)


def incident_cell(k, extra=()):
    E = [F(0)] * nE
    for (a, b), v in (((0, 5), -3),) + tuple(extra):
        i, s = cell.seam(a, b)
        E[i] += s * v
    for a, b in ((0, 1), (1, 7), (7, 0)):
        i, s = cell.seam(a, b)
        E[i] += s * 3 * k
    return cell.step(tuple(E), tuple([F(0)] * nF))          # S waits one registered step


# ---------------------------------------------------------------- D2 on the cell
def run_d2(k, link_phase=None, weight=None, g=None, track=None):
    E, B = incident_cell(k, extra=(((0, 1), 3),))
    m = [UP] * 12
    m[1] = DOWN
    state = [(1 / math.sqrt(2) if (link_phase or weight) else F(1), tuple(m), (("ctrl", c),), E, B) for c in (0, 1)]
    expo = {0: F(0), 1: F(0)}
    for x, y in ((1, 7), (7, 0), (0, 1)):
        if track is not None:
            for amp, mm, tags, EE, BB in state:
                expo[dict(tags)["ctrl"]] += track(EE, BB, *cell.step(EE, BB))
        state = wait(cell, state, weight=weight, g=g)
        state = exchange(cell, state, x, y, when=lambda tags: dict(tags)["ctrl"] == 1, link_phase=link_phase)
    if track is not None:
        for amp, mm, tags, EE, BB in state:
            expo[dict(tags)["ctrl"]] += track(EE, BB, *cell.step(EE, BB))
    state = wait(cell, state, weight=weight, g=g)
    return (state, expo) if track is not None else state


def action_form(E, B, E2, B2):          # both values read before the step
    return H / 2 * (sum(x * x for x in E) - sum(x * x for x in B))


def electric_form(E, B, E2, B2):        # electric part alone: h * sum(E^2)/2 = 3 * h * 9 * sum(E^2)/54
    return H / 2 * sum(x * x for x in E)


def budget_form(E, B, E2, B2):          # h times the row 26 field budget: E^2/2 on seams, B B'/2 on faces
    return H / 2 * (sum(x * x for x in E) + sum(x * y for x, y in zip(B, B2)))


d2 = {}
runs = {k: run_d2(k) for k in (1, 0, -1)}
shift = word_difference(runs[0], ctrl_index)
assert all(word_difference(runs[k], ctrl_index) == shift for k in runs)
d2["registers_that_differ"] = [sum(map(bool, shift[0])), sum(map(bool, shift[1]))]
d2["face_value_at_start"] = {str(k): str(incident_cell(k, extra=(((0, 1), 3),))[1][fi]) for k in runs}
d2["matter"] = {str(k): [exact(reading(st, ctrl_index, +1)), exact(reading(st, ctrl_index, +1, quadrature=True))] for k, st in runs.items()}
d2["joint"] = {str(k): [exact(reading(st, ctrl_index, +1, shift)), exact(reading(st, ctrl_index, +1, shift, True))] for k, st in runs.items()}
for st in runs.values():
    assert st[0][1] == st[1][1], "the carried single did not return"
ladder = {}
for label, turns in (("1/6 turn", 1 / 6), ("1/360 turn", 1 / 360), ("2^-20 turn", 2.0 ** -20)):
    theta = 2 * math.pi * turns

    def alpha(a, b, theta=theta):
        ring = {(0, 1): 1, (1, 7): 1, (7, 0): 1, (1, 0): -1, (7, 1): -1, (0, 7): -1}
        return ring.get((a, b), 0) * theta / 9
    st = run_d2(0, link_phase=alpha)
    ladder[label] = {"joint": [reading(st, ctrl_index, +1, shift), reading(st, ctrl_index, +1, shift, True)],
                     "matter": [reading(st, ctrl_index, +1), reading(st, ctrl_index, +1, quadrature=True)],
                     "closed_form": [(1 + math.cos(theta)) / 2, (1 - math.sin(theta)) / 2]}
d2["C1_planted_link_phase"] = ladder
# planted gradient phase: no circulation
chi = {p: (7 * p * p + 3 * p) % 11 for p in range(12)}
st = run_d2(0, link_phase=lambda a, b: math.pi * (chi[b] - chi[a]) / 23)
d2["C2_gradient"] = [reading(st, ctrl_index, +1, shift), reading(st, ctrl_index, +1, shift, True)]
# unread copy of the alternative
st = [(amp, m, tags + (("copy", dict(tags)["ctrl"]),), E, B) for amp, m, tags, E, B in runs[0]]
d2["C4_unread_copy"] = exact(reading(st, ctrl_index, +1, shift))
# quadratic word phases: exact exponents, and the reading with the phase really applied
for name, form in (("action_form_E2_minus_B2", action_form), ("electric_form_E2", electric_form),
                   ("budget_form_E2_plus_BB'", budget_form)):
    rel = {}
    for k in (1, 0, -1):
        _, expo = run_d2(k, track=form)
        rel[k] = expo[1] - expo[0]
    slope = (rel[1] - rel[-1]) / 2
    affine = rel[1] - rel[0] == rel[0] - rel[-1]
    applied = {}
    for g in (0.01, 1.0):
        for k in (1, 0, -1):
            st = run_d2(k, weight=form, g=g)
            got = [reading(st, ctrl_index, +1, shift), reading(st, ctrl_index, +1, shift, True)]
            want = [(1 + math.cos(g * float(rel[k]))) / 2, (1 - math.sin(g * float(rel[k]))) / 2]
            assert max(abs(a - b) for a, b in zip(got, want)) < 1e-12, (name, g, k, got, want)
            applied[f"g={g}, k={k}"] = [got, [reading(st, ctrl_index, +1), reading(st, ctrl_index, +1, quadrature=True)]]
    d2[name] = {"relative_exponent": {str(k): str(v) for k, v in rel.items()}, "affine_in_setting": affine,
                "slope_per_unit_setting": str(slope), "slope_float": float(slope),
                "joint_then_matter_readings_with_phase_applied": applied}
out["D2_cell"] = d2


# ---------------------------------------------------------------- D1 on the cell
def run_d1(k, track=None, weight=None, g=None):
    E, B = incident_cell(k)
    m = [UP] * 12
    m[0], m[1] = DBL, VAC
    state = repair(cell, [(F(1) if weight is None else 1.0, tuple(m), (), E, B)], 0, 1)
    expo = [F(0)] * len(state)
    for x, y in ((1, 7), (7, 0), (0, 1), (7, 0)):
        if track is not None:
            expo = [e + track(t[3], t[4], *cell.step(t[3], t[4])) for e, t in zip(expo, state)]
        state = wait(cell, state, weight=weight, g=g)
        state = exchange(cell, state, x, y)
    if track is not None:
        expo = [e + track(t[3], t[4], *cell.step(t[3], t[4])) for e, t in zip(expo, state)]
    state = wait(cell, state, weight=weight, g=g)
    return (state, expo) if track is not None else state


d1 = {}
idx1 = pair_index(0, 1)
runs = {k: run_d1(k) for k in (1, 0, -1)}
shift1 = word_difference(runs[0], idx1)
assert all(word_difference(runs[k], idx1) == shift1 for k in runs)
d1["registers_that_differ"] = [sum(map(bool, shift1[0])), sum(map(bool, shift1[1]))]
d1["matter"] = {str(k): [exact(reading(st, idx1, -1)), exact(reading(st, idx1, -1, quadrature=True))] for k, st in runs.items()}
d1["joint"] = {str(k): [exact(reading(st, idx1, -1, shift1)), exact(reading(st, idx1, -1, shift1, True))] for k, st in runs.items()}
rel = {}
for k in (1, 0, -1):
    st, expo = run_d1(k, track=action_form)
    by = {}
    for t, e in zip(st, expo):
        by.setdefault(tuple(x for x in t[2] if x[0] == "collar"), {})[idx1(t[1], t[2])[0]] = e
    vals = {v[0] - v[1] for v in by.values()}
    assert len(vals) == 1
    rel[k] = vals.pop()
d1["action_form_relative_exponent"] = {str(k): str(v) for k, v in rel.items()}
d1["action_form_slope"] = str((rel[1] - rel[-1]) / 2)
out["D1_cell"] = d1

# ---------------------------------------------------------------- D3 on one face-free seam (two ports, no face)
line = Chart(range(2), [(0, 1)], [])
d3 = {}
for value in (3, 0, -3):
    for name, form, g in (("unit weight", None, None), ("action or electric form, g=+1", electric_form, 1.0),
                          ("electric form, g=-1 (Hamiltonian sign)", electric_form, -1.0)):
        st = []
        for c in (0, 1):
            term = [(1 / math.sqrt(2), (DOWN, UP), (("ctrl", c),), (F(value),), ())]
            if c == 0:
                term = exchange(line, term, 0, 1)
            term = wait(line, term, weight=form, g=g)
            if c == 1:
                term = exchange(line, term, 0, 1)
            term = wait(line, term, weight=form, g=g)
            st += term
        d3[f"seam value {value}, {name}"] = [round(reading(st, ctrl_index, +1), 12), round(reading(st, ctrl_index, +1, quadrature=True), 12)]
    q = -3
    d3[f"seam value {value}, closed forms"] = {
        "delayed minus prompt exponent per unit g": str(H / 2 * (F(value) ** 2 - F(value + 3) ** 2)),
        "q h E - h q^2/2": str(q * H * value - H * q * q / 2),
    }
out["D3_single_face_free_seam"] = d3

# ---------------------------------------------------------------- E1, E3 on the cell
def bits_law(state, nbits):
    groups = {}
    norm = 0
    for amp, m, tags, E, B in state:
        c = tuple(v for t, v in tags if t == "ctrl")[0]
        groups.setdefault((m, E, B), {})[c] = groups.setdefault((m, E, B), {}).get(c, 0) + amp
        norm += abs(amp) ** 2
    law = {}
    for signs in product((1, -1), repeat=nbits):
        tot = 0
        for col in groups.values():
            a = sum(v * math.prod(s ** bit for s, bit in zip(signs, c)) for c, v in col.items())
            tot += abs(a) ** 2
        law[signs] = tot / (2 ** nbits) / norm
    return law


def prepared():
    E = [F(0)] * nE
    for (a, b), v in (((0, 5), -3), ((0, 1), 3)):
        i, s = cell.seam(a, b)
        E[i] += s * v
    m = [UP] * 12
    m[1] = DOWN
    return tuple(m), tuple(E), tuple([F(0)] * nF)


e1 = {}
for label, between in (("none", ()), ("one step", (False,)), ("step and inverse", (False, True)), ("three steps", (False,) * 3)):
    m, E, B = prepared()
    state = [(F(1), m, (("ctrl", (c1, c2)),), E, B) for c1 in (0, 1) for c2 in (0, 1)]
    for x, y in ((1, 7), (7, 0), (0, 1)):
        state = exchange(cell, state, x, y, when=lambda tags: dict(tags)["ctrl"][0] == 1)
    for inv in between:
        state = wait(cell, state, inverse=inv)
    for x, y in ((1, 7), (7, 0), (0, 1)):
        state = exchange(cell, state, x, y, when=lambda tags: dict(tags)["ctrl"][1] == 1)
    law = bits_law(state, 2)
    e1[label] = {"P_agree": str(F(law[1, 1] + law[-1, -1])), "P_first_bright": str(F(law[1, 1] + law[1, -1])),
                 "law": {str(k): str(F(v)) for k, v in law.items()}}
out["E1_one_single_two_transports"] = e1

# Variant with two different -e singles, each carried once around the same face.
# The second single starts at port 9 (neighbour of port 1, off the face), enters at port 1 after the first
# has returned and been moved out to port 8, goes around, and leaves again.
def e1_two_charges():
    E = [F(0)] * nE
    for (a, b), v in (((0, 5), -3), ((0, 1), 3)):
        i, s = cell.seam(a, b)
        E[i] += s * v
    m = [UP] * 12
    m[1] = DOWN
    m[9] = DOWN            # second charged single; its Gauss string is left out, the null does not need it
    state = [(F(1), tuple(m), (("ctrl", (c1, c2)),), tuple(E), tuple([F(0)] * nF)) for c1 in (0, 1) for c2 in (0, 1)]
    for x, y in ((1, 7), (7, 0), (0, 1)):
        state = exchange(cell, state, x, y, when=lambda tags: dict(tags)["ctrl"][0] == 1)
    state = exchange(cell, state, 1, 8)          # first single out of the face (unconditional)
    state = exchange(cell, state, 9, 1)          # second single in (unconditional)
    for x, y in ((1, 7), (7, 0), (0, 1)):
        state = exchange(cell, state, x, y, when=lambda tags: dict(tags)["ctrl"][1] == 1)
    law = bits_law(state, 2)
    return str(F(law[1, 1] + law[-1, -1]))


out["E1_two_different_singles_same_face"] = {"P_agree": e1_two_charges()}

e3 = {}
theta = math.pi / 3
for label, phase in (("forward", theta), ("blank", None), ("reverse", -theta)):
    for steps in (0, 1):
        m, E, B = prepared()
        E2 = list(E)
        for a, b in ((0, 1), (1, 7), (7, 0)):
            i, s = cell.seam(a, b)
            E2[i] += s * 3
        fields = [(1.0, E)] if phase is None else [(1 / math.sqrt(2), E), (cmath.exp(1j * phase) / math.sqrt(2), tuple(E2))]
        state = [(a, m, (("ctrl", (c,)),), EE, B) for a, EE in fields for c in (0, 1)]
        state = wait(cell, state, n=steps)
        for x, y in ((1, 7), (7, 0), (0, 1)):
            state = exchange(cell, state, x, y, when=lambda tags: dict(tags)["ctrl"][0] == 1)
        law = bits_law(state, 1)
        quad = bits_law([(a * (1j if dict(t)["ctrl"][0] else 1), mm, t, EE, BB) for a, mm, t, EE, BB in state], 1)
        e3[f"{label}, {steps} step"] = [round(law[(1,)], 12), round(quad[(1,)], 12)]
e3["closed_forms_at_pi_over_3"] = [0.5 + math.cos(theta) / 4, 0.5 + math.sin(theta) / 4, 0.5 - math.sin(theta) / 4]
out["E3_sector_phase"] = e3


# ---------------------------------------------------------------- E2: two births on one seam
def x_read(state, port, tag):
    new = []
    for amp, m, tags, E, B in state:
        assert m[port] in (UP, DOWN)
        for r in (1, -1):
            c = F(1, 2) * (1 if m[port] == UP else r)
            for nxt, sgn in ((UP, 1), (DOWN, r)):
                m2 = list(m)
                m2[port] = nxt
                new.append((amp * c * sgn, tuple(m2), tags + ((tag, r),), E, B))
    return new


def e2(chart, a, b, spare_double, spare_vacancy, value, steps, weight=None, g=None, n_ports=12, read_between=False):
    m = [UP] * n_ports
    m[a], m[b], m[spare_double], m[spare_vacancy] = DBL, VAC, DBL, VAC
    E = [F(0)] * len(chart.seams)
    i, s = chart.seam(a, b)
    E[i] = s * F(value)
    state = [(F(1) if weight is None else 1.0, tuple(m), (), tuple(E), tuple([F(0)] * len(chart.faces)))]
    state = repair(chart, state, a, b)
    state = x_read(x_read(state, a, "1a"), b, "1b")
    if read_between:                      # a seam end reads the seam sharply between the births
        state = [(amp, mm, tags + (("seam read", EE[i]),), EE, BB) for amp, mm, tags, EE, BB in state]
    state = wait(chart, state, n=steps, weight=weight, g=g)
    state = exchange(chart, state, a, spare_double)
    state = exchange(chart, state, b, spare_vacancy)
    state = repair(chart, state, a, b)
    state = x_read(x_read(state, a, "2a"), b, "2b")
    groups = {}
    for amp, mm, tags, EE, BB in state:
        groups[(mm, tags, EE, BB)] = groups.get((mm, tags, EE, BB), 0) + amp
    law = {}
    for (mm, tags, EE, BB), amp in groups.items():
        r = dict(t for t in tags if t[0] in ("1a", "1b", "2a", "2b"))
        key = (r["1a"] * r["1b"], r["2a"] * r["2b"])
        law[key] = law.get(key, 0) + abs(amp) ** 2
    total = sum(law.values())
    return {k: v / total for k, v in law.items()}


e2_out = {}
for value, steps in product((0, 3, -3), (0, 1, 2)):
    law = e2(cell, 0, 1, 10, 8, value, steps)
    e2_out[f"cell seam (0,1), value {value}, {steps} steps"] = {
        "P_agree": str(F(law[1, 1] + law[-1, -1])), "P_pair1_opposite": str(F(law[-1, 1] + law[-1, -1])),
        "P_pair2_opposite": str(F(law[1, -1] + law[-1, -1]))}
# a face-free seam: three ports on a line, seam (1,2) the birth seam; spare double at 0 next to 1, spare vacancy at 3
tree = Chart(range(4), [(0, 1), (1, 2), (2, 3)], [])
for value, steps in product((0, 3, -3), (0, 1, 2)):
    law = e2(tree, 1, 2, 0, 3, value, steps, n_ports=4)
    e2_out[f"face-free line, value {value}, {steps} steps"] = {"P_agree": str(F(law[1, 1] + law[-1, -1]))}
law = e2(tree, 1, 2, 0, 3, 0, 0, n_ports=4, read_between=True)
e2_out["face-free line, value 0, seam read sharply between the births"] = {"P_agree": str(F(law[1, 1] + law[-1, -1]))}
# what a quadratic word phase does to this matter-only record on a face-free seam
for value, steps in product((0, 3, -3), (0, 1, 2)):
    law = e2(tree, 1, 2, 0, 3, value, steps, weight=electric_form, g=0.2, n_ports=4)
    got = law[1, 1] + law[-1, -1]
    # the two sectors of the birth seam hold value+3 and value: relative exponent g * steps * (h/2) * ((value+3)^2 - value^2)
    want = 0.5 + 0.25 * math.cos(0.2 * steps * float(H / 2) * ((value + 3) ** 2 - value ** 2))
    assert abs(got - want) < 1e-12, (value, steps, got, want)
    e2_out[f"face-free line, value {value}, {steps} steps, electric form g=0.2"] = {"P_agree": round(got, 12), "closed_form": round(want, 12)}
out["E2_two_births_on_one_seam"] = e2_out

# ---------------------------------------------------------------- primitives against the registered code
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term  # noqa: E402
from model.executable_model.carrier import CELL_SEAMS as REGISTERED_SEAMS  # noqa: E402

assert tuple(CHARGE_THIRDS) == Q and tuple(REGISTERED_SEAMS) == CELL_SEAMS
two = Chart(range(2), [(0, 1)], [])
checked = 0
for left, right in product(range(7), repeat=2):
    for flux in (F(0), F(3), F(-7, 3)):
        for a, b in ((0, 1), (1, 0)):
            m = [None, None]
            m[a], m[b] = left, right
            Ein = (flux if a < b else -flux,)
            mine = repair(two, [(F(1), tuple(m), (), Ein, ())], a, b)
            reg = repair_terms(left, right, flux)
            assert len(mine) == len(reg)
            got = sorted((t[1][a], t[1][b], F(t[0]), (t[3][0] if a < b else -t[3][0]),
                          tuple((c[3], c[4]) for c in t[2])) for t in mine)
            want = sorted((t.left, t.right, F(str(t.amplitude)), F(t.flux), ((t.collar,) if t.collar else ())) for t in reg)
            assert got == want, (left, right, flux, got, want)
            mine = exchange(two, [(F(1), tuple(m), (), Ein, ())], a, b)
            reg = swap_term(left, right, flux)
            assert (mine[0][1][a], mine[0][1][b], mine[0][0], (mine[0][3][0] if a < b else -mine[0][3][0])) == \
                   (reg.left, reg.right, reg.amplitude, reg.flux)
            checked += 2
rng = random.Random(CHECK_SEED)
step_checks = 0
for trial in range(20):
    init = {s: F(rng.randint(-30, 30), rng.choice((1, 3, 7))) for s in cell.seams}
    field = ElectricField(cell.seams, init, faces=cell.faces)
    E = tuple(init[s] for s in cell.seams)
    B = tuple([F(0)] * nF)
    for n in range(4):
        inverse = trial % 5 == 4 and n == 3
        field.step(H, inverse=inverse)
        E, B = cell.step(E, B, inverse=inverse)
        assert E == tuple(field.read(*s) for s in cell.seams)
        assert B == tuple(field._magnetic[f] for f in cell.faces)
        step_checks += 1
out["primitives_against_registered_code"] = {"material_term_comparisons": checked, "face_step_comparisons": step_checks,
                                             "result": "equal"}

print(write("independent-check.json", out), end="")
