"""Full-turn sign of the charged single on the registered one-cell code. Rows 07 and 06, exact arithmetic.

    python -B -m model.candidate_laws.reciprocal_seam.openwave.row_07.turn_sign.turn_sign --verify

R holds one sharp stock of the registered five-level code at one port of a twelve-port cell and a parked copy.
A controller books a word of registered exposures or vertex turns on the code of the stock in the turned arm.
R's path meter reads bright with probability (1 + Re c)/2, c the overlap of the turned arm with the parked arm,
and R reads the code charge of the turned arm with the registered table. Nothing moves a stock or writes a seam.

Readings (prereg.json): T1 the registered two-pulse family about each port axis in steps of 36 degrees; T2 the
n-th power of both certificate lifts of every port map of order n; T3 one exposure of the registered generator
through its period; T4 the certificate word of the identity map; F the half-turns that keep the charge; D the
exponential of the registered port sum and the half-turn relifted by it; E the half sky turn; J the generator of
the registered turn. Controls: K1 a planted record of type 2, K2 the perpendicular colour level, K3 the float
replica of coupled/make_tables.py, K4 half-turns that fail the fixed-charge reading.

Reading P was added after the first run of T1 to J and is read by no criterion of prereg.json: the planted record
of K1 carried along the same certificate words, each vertex turn by its continuous lift. Its sign on a word with
the identity port map records whether the word is an odd or an even number of full sky turns.

All amplitudes are exact elements of the field of twentieth roots of unity (experiments/sky_turn/cyc20.py).
--write stores turn-sign.json beside this file. --verify recomputes, compares and writes nothing.
"""
import argparse
import hashlib
import json
from fractions import Fraction as F
from functools import cache
from pathlib import Path

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP

from ...experiments.sky_turn.cyc20 import C, I as IM, LEN_V, LEN_W, ONE, ZERO, q5, selftest
from ...premises.spin_and_exchange import lifts as registered
from ...receipts import matches

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
OUT = HERE / "turn-sign.json"
PREREG = HERE / "prereg.json"
PREREG_SHA256 = "997eb775e687541c56a795d8f8fd30aa6c0a317f30e893d413af767f5b3a36b3"
RELEASE = "20261203-electric-seams-v1"
RS = "model/candidate_laws/reciprocal_seam/"
INPUTS = [RS + "SPEC.md", RS + "coupled/make_tables.py", RS + "coupled/gauge/atomic-rechart.json", RS + "electric.py",
          "model/experiments/joined_seam/current_epoch.py", "model/experiments/joined_seam/replay.py",
          RS + "openwave/experiments/sky_turn/cyc20.py", RS + "openwave/premises/spin_and_exchange/lifts.py"]
ON_FILE = {
    "junction": RS + "openwave/row_07/exchange-routes.json",
    "cell_rechart": RS + "openwave/row_07/rotation.json",
    "charge_keeping": RS + "openwave/premises/spin_and_exchange/charge-average.json",
    "exchange_kernel": RS + "openwave/premises/spin_and_exchange/exchange.json",
    "six_ring": RS + "openwave/experiments/charge_turn_collision/result.json",
    "weak_lift": RS + "openwave/row_02/defect_comparison/electron_decision/spin_measurement/weak-lift.json",
    "sky_turn": RS + "openwave/experiments/sky_turn/sky-turn.json",
    "paired_signs": RS + "openwave/row_04/release-certificate.json",
}
PORTS = range(12)
IDENT = tuple(PORTS)
STEP = 2          # one step of this test is 36 degrees: two twentieths of a turn
LEVELS = ("colour_1", "colour_2", "colour_3", "upper", "lower", "double")
assert (VACANT, WEAK_UP, WEAK_DOWN, DOUBLE) == (0, 4, 5, 6) and CHARGE_THIRDS == (0, 1, 1, 1, 0, -3, -3)
CHARGE = dict(zip(LEVELS, (1, 1, 1, CHARGE_THIRDS[WEAK_UP], CHARGE_THIRDS[WEAK_DOWN], CHARGE_THIRDS[DOUBLE])))
HALF = F(1, 2)
MINUS = ZERO - ONE


# ------------------------------------------------------------------ exact matrices over Q(zeta20)
def eye(n):
    return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]


def mm(a, b):
    return [[sum((a[i][k] * b[k][j] for k in range(len(b))), ZERO) for j in range(len(b[0]))] for i in range(len(a))]


def dag(a):
    return [[a[j][i].conj() for j in range(len(a))] for i in range(len(a[0]))]


def add(a, b, sign=1):
    return [[x + y * sign for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def scal(a, s):
    return [[x * s for x in row] for row in a]


def eqm(a, b):
    return all(x == y for ra, rb in zip(a, b) for x, y in zip(ra, rb))


def trace(a):
    return sum((a[i][i] for i in range(len(a))), ZERO)


def det(a):
    if len(a) == 2:
        return a[0][0] * a[1][1] - a[0][1] * a[1][0]
    return sum((a[0][j] * det([row[:j] + row[j + 1:] for row in a[1:]]) * (-1) ** j for j in range(len(a))), ZERO)


def real(x):
    return (x + x.conj()) * HALF


def imag(x):
    return (x - x.conj()) * (ZERO - IM) * HALF


def text(x):
    """Exact form a + b*sqrt(5), with an imaginary part where there is one.

    A value outside Q(sqrt5, i) (the planted record at odd multiples of 18 degrees) is printed as a decimal
    with a leading '~'; no criterion reads such a value.
    """
    re, im = real(x), imag(x)
    if re.q5() is None or im.q5() is None:
        value = x.value()
        return f"~{value.real:.12f}" if abs(value.imag) < 1e-13 else f"~{value.real:.12f}{value.imag:+.12f}i"
    if im.zero():
        return re.text()
    part = {"1": "i", "-1": "-i"}.get(im.text(), f"i*({im.text()})")
    return part if re.zero() else f"{re.text()} + {part}"


def cos(k):
    """cos of k twentieths of a turn (k * 18 degrees)."""
    return (C.zeta(k) + C.zeta(-k)) * HALF


def sin(k):
    return (C.zeta(k) - C.zeta(-k)) * (ZERO - IM) * HALF


def to_c(x):
    x = sp.expand(sp.sympify(x))
    b = x.coeff(sp.sqrt(5))
    a = sp.expand(x - b * sp.sqrt(5))
    assert a.is_Rational and b.is_Rational, x
    return q5(F(int(a.p), int(a.q)), F(int(b.p), int(b.q)))


# ------------------------------------------------------------------ the registered code of one cell
class Cell:
    def __init__(self):
        selftest()
        frame, conjugate = oriented_cell_frames()
        inv_v, inv_w = LEN_V.inv(), LEN_W.inv()
        self.v = [[to_c(frame[i, p]) * inv_v for i in range(3)] for p in PORTS]      # unit slow-band directions
        self.w = [[to_c(conjugate[i, p]) * inv_w for i in range(3)] for p in PORTS]  # unit conjugate directions
        for vec in self.v + self.w:
            assert sum((x * x for x in vec), ZERO) == ONE
        self.opposite = [next(q for q in PORTS if all((a + b).zero() for a, b in zip(self.v[p], self.v[q])))
                         for p in PORTS]
        self.P = [scal(add(add(eye(3), self.outer(v), -1), scal(self.cross(v), IM), -1), HALF) for v in self.v]
        self.Q = [scal(add(eye(2), self.pauli(w)), HALF) for w in self.w]
        for p in PORTS:
            assert eqm(mm(self.P[p], self.P[p]), self.P[p]) and eqm(mm(self.Q[p], self.Q[p]), self.Q[p])
            assert eqm(dag(self.P[p]), self.P[p]) and eqm(dag(self.Q[p]), self.Q[p])
            assert trace(self.P[p]) == ONE and trace(self.Q[p]) == ONE
        cert = json.loads((ROOT / RS / "coupled/gauge/atomic-rechart.json").read_bytes())
        self.rows = [(tuple(r["map"]), [tuple(w) for w in r["vertex_generator_words"]])
                     for r in cert["port_maps_and_native_word_witnesses"]]
        self.generating_ports = cert["smallest_tested_generating_ports"]
        self.two_pulse = [tuple(x) for x in cert["two_pulse_vertex_generators"]]
        assert all(self.opposite[a] == b for a, b in self.two_pulse), "opposite ports differ from the certificate"

    @staticmethod
    def outer(v):
        return [[a * b for b in v] for a in v]

    @staticmethod
    def cross(v):
        x, y, z = v
        return [[ZERO, ZERO - z, y], [z, ZERO, ZERO - x], [ZERO - y, x, ZERO]]

    @staticmethod
    def pauli(w):
        x, y, z = w
        return [[z, x - IM * y], [x + IM * y, ZERO - z]]

    def pulse(self, p, k):
        """The registered pulse(p, t) at t = k twentieths of a turn, as (colour block, weak block)."""
        return (add(eye(3), scal(self.P[p], C.zeta(k) - ONE)), add(eye(2), scal(self.Q[p], C.zeta(-k) - ONE)))

    def family(self, p, j):
        """R_p(j) = pulse(opp(p), -j*36deg) pulse(p, j*36deg); j = 2 is the registered vertex turn."""
        return mul(self.pulse(self.opposite[p], -STEP * j), self.pulse(p, STEP * j))

    @cache
    def rot(self, p):
        return self.family(p, 2)

    def lift(self, word):
        u = (eye(3), eye(2))
        for p in word:
            u = mul(self.rot(p), u)
        return u

    def port_map(self, u):
        """The g with u H_p u^dag = H_g(p) on both blocks, or None."""
        out = []
        for p in PORTS:
            a = mm(mm(u[0], self.P[p]), dag(u[0]))
            b = mm(mm(u[1], self.Q[p]), dag(u[1]))
            hit = [q for q in PORTS if eqm(a, self.P[q]) and eqm(b, self.Q[q])]
            if len(hit) != 1:
                return None
            out.append(hit[0])
        return tuple(out)

    def planted(self, p, j):
        """K1: S_p(j) = cos(j*18deg) I - i sin(j*18deg) v_p.sigma on a declared two-level record."""
        return add(scal(eye(2), cos(j)), scal(self.pauli(self.v[p]), IM * sin(j)), -1)

    def perpendicular_colour(self, p):
        hit = [i for i in range(3) if self.v[p][i].zero()]
        assert len(hit) == 1
        return hit[0]


def mul(a, b):
    return (mm(a[0], b[0]), mm(a[1], b[1]))


def power(u, n):
    out = (eye(3), eye(2))
    for _ in range(n):
        out = mul(u, out)
    return out


def amplitudes(u):
    """Overlap of the turned arm with the parked arm for each sharp level."""
    c, w = u
    return {"colour_1": c[0][0], "colour_2": c[1][1], "colour_3": c[2][2],
            "upper": w[0][0], "lower": w[1][1], "double": det(w)}


def stays(u, level):
    """Probability that the turned arm reads the charge of the prepared level."""
    c, w = u
    if level == "double":
        return ONE
    block, i = (w, {"upper": 0, "lower": 1}[level]) if level in ("upper", "lower") else (c, int(level[-1]) - 1)
    same = [k for k in range(len(block))
            if (block is w and CHARGE[("upper", "lower")[k]] == CHARGE[level]) or block is c]
    return sum((block[k][i] * block[k][i].conj() for k in same), ZERO)


def bright(c):
    return text((ONE + real(c)) * HALF)


def sign_of(block):
    n = len(block)
    if eqm(block, eye(n)):
        return 1
    if eqm(block, scal(eye(n), MINUS)):
        return -1
    return None


def compose(g, h):
    return tuple(g[h[p]] for p in PORTS)


def order(g):
    x, n = g, 1
    while x != IDENT:
        x, n = compose(g, x), n + 1
    return n


def sha(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()


def preregistration_sha256():
    return hashlib.sha256(PREREG.read_bytes()).hexdigest()


# ------------------------------------------------------------------ readings
def reading_t1(cell):
    ports, re_is_cos, polar_is_cos, planted_ok, colour_is_rotation = [], 0, 0, 0, 0
    for p in PORTS:
        series = [cell.family(p, j) for j in range(21)]
        lower = [amplitudes(u)["lower"] for u in series]
        i = cell.perpendicular_colour(p)
        polar = [u[0][i][i] for u in series]
        plant = [cell.planted(p, j)[1][1] for j in range(21)]
        re_is_cos += all(real(c) == cos(STEP * j) for j, c in enumerate(lower))
        polar_is_cos += all(c == cos(STEP * j) for j, c in enumerate(polar))
        planted_ok += plant[10] == MINUS and plant[20] == ONE
        rodrigues = all(eqm(u[0], add(add(scal(eye(3), cos(STEP * j)),
                                          scal(cell.outer(cell.v[p]), ONE - cos(STEP * j))),
                                      scal(cell.cross(cell.v[p]), sin(STEP * j)))) for j, u in enumerate(series))
        weak_form = all(eqm(u[1], add(scal(eye(2), cos(STEP * j)),
                                      scal(cell.pauli(cell.w[p]), IM * sin(STEP * j)), -1))
                        for j, u in enumerate(series))
        colour_is_rotation += rodrigues and weak_form
        ports.append({"port": p, "opposite": cell.opposite[p],
                      "lower_c_at_half_one_three_halves_two_turns": [text(lower[j]) for j in (5, 10, 15, 20)],
                      "lower_reads_minus_e_at_half_and_one_turn": [text(stays(series[j], "lower")) for j in (5, 10)],
                      "polar_c_at_half_one_two_turns": [text(polar[j]) for j in (5, 10, 20)],
                      "planted_c_at_half_one_two_turns": [text(plant[j]) for j in (5, 10, 20)]})
    p = cell.two_pulse[2][0]
    series = [cell.family(p, j) for j in range(21)]
    example = {"port": p, "step_degrees": 36,
               "lower_bright": [bright(amplitudes(u)["lower"]) for u in series],
               "polar_bright": [bright(u[0][cell.perpendicular_colour(p)][cell.perpendicular_colour(p)])
                                for u in series],
               "planted_bright": [bright(cell.planted(p, j)[1][1]) for j in range(21)],
               "lower_reads_minus_e": [text(stays(u, "lower")) for u in series]}
    return {"ports": ports, "example_series_j_0_to_20": example,
            "ports_where_the_colour_block_is_the_rotation_by_j_36deg_and_the_weak_block_is_cos_minus_i_sin_w_sigma":
                colour_is_rotation,
            "ports_where_re_c_of_the_lower_single_equals_cos_j_36deg_at_every_j": re_is_cos,
            "ports_where_the_polar_control_equals_cos_j_36deg_at_every_j": polar_is_cos,
            "ports_where_the_lower_single_reads_plus_one_after_one_full_turn":
                sum(amplitudes(cell.family(p, 10))["lower"] == ONE for p in PORTS),
            "ports_where_the_lower_single_reads_minus_one_after_one_full_turn":
                sum(amplitudes(cell.family(p, 10))["lower"] == MINUS for p in PORTS),
            "ports_where_the_planted_record_reads_minus_one_then_plus_one": planted_ok,
            "ports_where_five_registered_vertex_turns_are_the_identity":
                sum(sign_of(power(cell.rot(p), 5)[0]) == 1 and sign_of(power(cell.rot(p), 5)[1]) == 1
                    for p in PORTS)}


def reading_t2(cell):
    by_order, lifts_plus, lifts_minus, covariant, unit_det = {}, 0, 0, 0, 0
    identity_words = {}
    half_turns = []
    for g, words in cell.rows:
        n = order(g)
        shortest = min(words, key=lambda w: (len(w), w))
        signs = []
        for word in words:
            u = cell.lift(word)
            covariant += cell.port_map(u) == g
            unit_det += det(u[0]) == ONE and det(u[1]) == ONE
            full = power(u, n)
            assert sign_of(full[0]) == 1, "the colour block of a full turn is not the identity"
            s = sign_of(full[1])
            assert s in (1, -1)
            signs.append(s)
            if n == 1:
                identity_words["[" + ",".join(map(str, word)) + "]"] = {
                    k: text(a) for k, a in amplitudes(u).items()}
            else:
                lifts_plus += s == 1
                lifts_minus += s == -1
            if n == 2:
                half_turns.append((g, word, u))
        if n == 1:
            continue
        row = by_order.setdefault(str(n), {"maps": 0, "both_words_minus_one": 0, "both_words_plus_one": 0,
                                           "one_word_each": 0, "shortest_word_minus_one": 0,
                                           "shortest_word_plus_one": 0})
        row["maps"] += 1
        row["both_words_minus_one"] += signs == [-1, -1]
        row["both_words_plus_one"] += signs == [1, 1]
        row["one_word_each"] += sorted(signs) == [-1, 1]
        s = signs[words.index(shortest)]
        row["shortest_word_minus_one"] += s == -1
        row["shortest_word_plus_one"] += s == 1
    return ({"full_turn_sign_on_the_lower_single_by_order_of_the_port_map": by_order,
             "port_maps_read": sum(row["maps"] for row in by_order.values()),
             "lifts_read": lifts_plus + lifts_minus, "lifts_reading_plus_one": lifts_plus,
             "lifts_reading_minus_one": lifts_minus,
             "lifts_with_the_certificate_port_map_on_all_twelve_generators": covariant,
             "lifts_with_unit_determinant_on_both_blocks": unit_det,
             "words_of_the_identity_map": identity_words}, half_turns)


def reading_t3(cell):
    identity, factor, c_full = 0, 0, []
    for p in PORTS:
        u = cell.pulse(p, 20)
        identity += sign_of(u[0]) == 1 and sign_of(u[1]) == 1
        factor += all(eqm(cell.pulse(p, STEP * j)[1],
                          scal(add(scal(eye(2), cos(j)), scal(cell.pauli(cell.w[p]), IM * sin(j)), -1), C.zeta(-j)))
                      for j in range(11))
        c_full.append(text(amplitudes(u)["lower"]))
    p = cell.two_pulse[2][0]
    return {"ports_where_the_exposure_of_360deg_is_the_identity_on_the_five_levels": identity,
            "ports_where_the_weak_block_is_exp_minus_i_t_over_2_times_the_turn_by_t_about_w": factor,
            "lower_c_after_the_full_exposure_by_port": c_full,
            "example_port": p,
            "example_lower_bright_j_0_to_10": [bright(amplitudes(cell.pulse(p, STEP * j))["lower"])
                                              for j in range(11)]}


def reading_f(cell, half_turns):
    counts, keeping, failing = {}, [], 0
    for g, word, u in half_turns:
        prob = text(stays(u, "lower"))
        counts[prob] = counts.get(prob, 0) + 1
        if stays(u, "lower") == ONE:
            series = {level: [text(amplitudes(power(u, k))[level]) for k in (1, 2, 3, 4)] for level in LEVELS}
            charge = [text(stays(power(u, k), "lower")) for k in (1, 2, 3, 4)]
            inside = [text(stays(cell.lift(word[:k]), "lower")) for k in range(1, len(word) + 1)]
            keeping.append({"port_map": list(g), "word": list(word),
                            "amplitude_after_1_2_3_4_half_turns": series,
                            "lower_reads_minus_e_after_1_2_3_4_half_turns": charge,
                            "lower_reads_minus_e_after_each_vertex_turn_of_one_half_turn": inside,
                            "bright_after_one_and_two_full_turns": {level: [bright(amplitudes(power(u, k))[level])
                                                                           for k in (2, 4)] for level in LEVELS}})
        else:
            failing += 1
    return {"half_turn_lifts": len(half_turns),
            "probability_that_the_lower_single_reads_minus_e_after_one_half_turn_counts": counts,
            "lifts_that_keep_the_charge": len(keeping), "lifts_that_fail_the_fixed_charge_reading": failing,
            "maps_that_keep_the_charge": sorted({tuple(k["port_map"]) for k in keeping}),
            "charge_keeping_lifts": keeping}, keeping


def reading_d(cell, keeping, central_word):
    sum_p = [[sum((cell.P[p][i][j] for p in PORTS), ZERO) for j in range(3)] for i in range(3)]
    sum_q = [[sum((cell.Q[p][i][j] for p in PORTS), ZERO) for j in range(2)] for i in range(2)]
    port_sum = [text(x) for x in (sum_p[0][0], sum_p[1][1], sum_p[2][2], ZERO - sum_q[0][0], ZERO - sum_q[1][1])]
    scalar = eqm(sum_p, scal(eye(3), C.rat(4))) and eqm(sum_q, scal(eye(2), C.rat(6)))

    def exposure(k):                  # exp(i theta sum_p H_p) at theta = k * 9 degrees, from the scalar sums
        return (scal(eye(3), C.zeta(2 * k)), scal(eye(2), C.zeta(-3 * k)))
    quarter, eighth = exposure(10), exposure(5)
    z = cell.lift(central_word)
    relifts = []
    for k in keeping:
        h = cell.lift(k["word"])
        h2 = mul(h, eighth)
        five = det(h2[0]) * det(h2[1])
        relifts.append({"certificate_word": k["word"],
                        "same_port_map_on_all_twelve_generators": cell.port_map(h2) == cell.port_map(h),
                        "determinant_on_the_five_level_code": text(five),
                        "determinant_on_colour_and_weak_blocks": [text(det(h2[0])), text(det(h2[1]))],
                        "two_half_turns_are_the_identity_on_the_five_levels":
                            sign_of(power(h2, 2)[0]) == 1 and sign_of(power(h2, 2)[1]) == 1,
                        "amplitude_after_1_and_2_half_turns": {level: [text(amplitudes(power(h2, n))[level])
                                                                      for n in (1, 2)] for level in LEVELS},
                        "lower_reads_minus_e_after_1_and_2_half_turns": [text(stays(power(h2, n), "lower"))
                                                                         for n in (1, 2)]})
    return {"registered_port_sum_diagonal": port_sum, "port_sum_is_scalar_on_each_block": scalar,
            "exposure_of_the_port_sum_at_90deg": {"colour": text(quarter[0][0][0]), "weak": text(quarter[1][0][0])},
            "it_equals_the_certificate_word_of_the_identity_map": eqm(z[0], quarter[0]) and eqm(z[1], quarter[1]),
            "exposure_of_the_port_sum_at_45deg": {"colour": text(eighth[0][0][0]), "weak": text(eighth[1][0][0])},
            "charge_keeping_half_turn_relifted_by_the_45deg_exposure": relifts}


def reading_e(cell):
    weak_minus, weak_plus, colour_half, polar_reversed, planted_scalar = 0, 0, 0, 0, 0
    for p in PORTS:
        u = cell.family(p, 5)
        weak_minus += sign_of(u[1]) == -1
        weak_plus += sign_of(u[1]) == 1
        colour_half += eqm(u[0], add(scal(cell.outer(cell.v[p]), C.rat(2)), eye(3), -1)) and sign_of(u[0]) is None
        i = cell.perpendicular_colour(p)
        polar_reversed += u[0][i][i] == MINUS
        planted_scalar += sign_of(cell.planted(p, 5)) is not None
    if weak_minus + weak_plus == 12:
        verdict = "DECLARED IDENTITY"
    else:
        verdict = "STATE-DEPENDENT"
    return {"ports_where_the_weak_block_of_the_half_sky_turn_is_minus_identity": weak_minus,
            "ports_where_it_is_plus_identity": weak_plus,
            "ports_where_the_colour_block_is_the_half_turn_about_the_port_axis_and_no_multiple_of_the_identity":
                colour_half,
            "ports_where_the_polar_control_reads_minus_one": polar_reversed,
            "ports_where_the_planted_record_is_returned_in_every_state": planted_scalar,
            "classification": verdict}


def reading_j(cell):
    weak_unit, weak_half, colour_spin_one, traces, planted_traces = 0, 0, 0, set(), set()
    for p in PORTS:
        q = cell.opposite[p]
        g_c = add(cell.P[p], cell.P[q], -1)
        g_w = add(cell.Q[q], cell.Q[p], -1)                      # weak block of H_p - H_opp(p)
        square = mm(g_w, g_w)
        weak_unit += eqm(square, eye(2)) and trace(g_w).zero()
        weak_half += eqm(square, scal(eye(2), F(1, 4))) and trace(g_w).zero()
        colour_spin_one += (eqm(mm(mm(g_c, g_c), g_c), g_c) and trace(g_c).zero()
                            and trace(mm(g_c, g_c)) == C.rat(2))
        traces.add(text(trace(cell.rot(p)[1])))
        planted_traces.add(text(trace(cell.planted(p, 2))))
    return {"ports_where_the_generator_reads_plus_1_and_minus_1_on_the_weak_pair": weak_unit,
            "ports_where_it_reads_plus_half_and_minus_half_on_the_weak_pair": weak_half,
            "ports_where_it_reads_plus_1_0_minus_1_on_the_colour_triple": colour_spin_one,
            "trace_of_the_weak_block_of_the_registered_vertex_turn": sorted(traces),
            "trace_of_a_turn_of_72deg_on_a_record_of_magnitude_one_half": sorted(planted_traces)}


def reading_p(cell, keeping):
    """Added after the first run of T1 to J; no criterion of prereg.json reads it.

    The planted record of K1 carried along the certificate words, each vertex turn by its continuous lift S_p(2).
    On a word with the identity port map its sign is R's record of the class of the loop of sky turns: -1 for an
    odd number of full turns, +1 for an even number. The lower single is read on the same word.
    """
    def planted_lift(word):
        s = eye(2)
        for p in word:
            s = mm(cell.planted(p, 2), s)
        return s

    def planted_power(s, n):
        out = eye(2)
        for _ in range(n):
            out = mm(s, out)
        return out

    covariant, rule, read = 0, 0, 0
    table = {(a, b): 0 for a in (-1, 1) for b in (-1, 1)}                  # (planted record, lower single)
    identity_words = {}
    for g, words in cell.rows:
        n = order(g)
        for word in words:
            s = planted_lift(word)
            covariant += all(eqm(mm(mm(s, cell.pauli(cell.v[q])), dag(s)), cell.pauli(cell.v[g[q]])) for q in PORTS)
            planted_sign = sign_of(planted_power(s, n))
            lower_sign = sign_of(power(cell.lift(word), n)[1])
            assert planted_sign in (1, -1) and lower_sign in (1, -1)
            rule += lower_sign == planted_sign * (-1) ** (len(word) * n)
            if n == 1:
                identity_words["[" + ",".join(map(str, word)) + "]"] = {"planted": planted_sign, "lower": lower_sign}
                continue
            read += 1
            table[(planted_sign, lower_sign)] += 1
    charge_keeping = []
    for k in keeping:
        s, u = planted_lift(k["word"]), cell.lift(k["word"])
        charge_keeping.append({"word": k["word"], "vertex_turns_in_one_application_of_two_half_turns": 2 * len(k["word"]),
                               "planted_after_two_and_four_half_turns": [sign_of(planted_power(s, n)) for n in (2, 4)],
                               "lower_after_two_and_four_half_turns": [sign_of(power(u, n)[1]) for n in (2, 4)]})
    five = [(sign_of(planted_power(cell.planted(p, 2), 5)), sign_of(power(cell.rot(p), 5)[1])) for p in PORTS]
    ten = [(sign_of(planted_power(cell.planted(p, 2), 10)), sign_of(power(cell.rot(p), 10)[1])) for p in PORTS]
    return {"note": "added after the first run of T1 to J; no criterion of prereg.json reads it",
            "words_whose_planted_lift_has_the_certificate_port_map": covariant,
            "full_turn_words_read": read,
            "planted_minus_one_and_lower_minus_one": table[(-1, -1)],
            "planted_minus_one_and_lower_plus_one": table[(-1, 1)],
            "planted_plus_one_and_lower_minus_one": table[(1, -1)],
            "planted_plus_one_and_lower_plus_one": table[(1, 1)],
            "words_the_planted_record_reads_minus_one": table[(-1, -1)] + table[(-1, 1)],
            "words_the_planted_record_reads_plus_one": table[(1, -1)] + table[(1, 1)],
            "words_where_the_two_signs_agree": table[(-1, -1)] + table[(1, 1)],
            "words_where_the_two_signs_differ": table[(-1, 1)] + table[(1, -1)],
            "words_of_120_where_the_lower_sign_is_the_planted_sign_times_minus_one_to_the_number_of_vertex_turns": rule,
            "words_of_the_identity_map": identity_words,
            "charge_keeping_half_turn_words": charge_keeping,
            "five_vertex_turns_about_one_port": {
                "ports_where_the_planted_record_reads_minus_one": sum(a == -1 for a, _ in five),
                "ports_where_the_lower_single_reads_plus_one": sum(b == 1 for _, b in five)},
            "ten_vertex_turns_about_one_port": {
                "ports_where_the_planted_record_reads_plus_one": sum(a == 1 for a, _ in ten),
                "ports_where_the_lower_single_reads_plus_one": sum(b == 1 for _, b in ten)}}


def controls(cell, t1, t2, f):
    rot, generators = registered.registered_float_turns()
    worst_rot, worst_h = 0.0, 0.0
    for p in PORTS:
        mine = np.zeros((5, 5), complex)
        c, w = cell.rot(p)
        mine[:3, :3] = [[x.value() for x in row] for row in c]
        mine[3:, 3:] = [[x.value() for x in row] for row in w]
        worst_rot = max(worst_rot, float(np.max(abs(mine - rot[p]))))
        h = np.zeros((5, 5), complex)
        h[:3, :3] = [[x.value() for x in row] for row in cell.P[p]]
        h[3:, 3:] = [[-x.value() for x in row] for row in cell.Q[p]]
        worst_h = max(worst_h, float(np.max(abs(h - generators[p]))))
    co_rotation = 0
    for p in PORTS:
        g = cell.port_map(cell.rot(p))
        s = cell.planted(p, 2)
        co_rotation += g is not None and all(
            eqm(mm(mm(s, cell.pauli(cell.v[q])), dag(s)), cell.pauli(cell.v[g[q]])) for q in PORTS)
    return {"K1_planted_type_2": {
                "ports_reading_minus_one_after_one_turn_and_plus_one_after_two":
                    t1["ports_where_the_planted_record_reads_minus_one_then_plus_one"],
                "ports_where_its_bloch_vector_follows_the_port_map_of_the_vertex_turn": co_rotation,
                "passes": t1["ports_where_the_planted_record_reads_minus_one_then_plus_one"] == 12
                and co_rotation == 12},
            "K2_polar": {"ports_reading_cos_j_36deg": t1["ports_where_the_polar_control_equals_cos_j_36deg_at_every_j"],
                         "passes": t1["ports_where_the_polar_control_equals_cos_j_36deg_at_every_j"] == 12},
            "K3_registered_replica": {
                "vertex_turns_within_1e-12_of_the_float_replica_of_make_tables": worst_rot < 1e-12,
                "generators_within_1e-12": worst_h < 1e-12,
                "lifts_covariant": t2["lifts_with_the_certificate_port_map_on_all_twelve_generators"],
                "lifts_unit_determinant": t2["lifts_with_unit_determinant_on_both_blocks"],
                "passes": worst_rot < 1e-12 and worst_h < 1e-12
                and t2["lifts_with_the_certificate_port_map_on_all_twelve_generators"] == 120
                and t2["lifts_with_unit_determinant_on_both_blocks"] == 120},
            "K4_fixed_charge_reader": {"half_turn_lifts_that_fail_it": f["lifts_that_fail_the_fixed_charge_reading"],
                                       "passes": f["lifts_that_fail_the_fixed_charge_reading"] > 0}}


def criteria(t1, t2, t3, f, d, e, j, filed):
    a1 = False
    a4 = False
    for k in f["charge_keeping_lifts"]:
        amp, br = k["amplitude_after_1_2_3_4_half_turns"], k["bright_after_one_and_two_full_turns"]
        if (amp["lower"][1] == "-1" and amp["lower"][3] == "1"
                and all(x == "1" for x in k["lower_reads_minus_e_after_1_2_3_4_half_turns"])
                and amp["double"][1] == "1" and all(amp[c][1] == "1" for c in ("colour_1", "colour_2", "colour_3"))
                and br["lower"] == ["0", "1"]):
            a1 = True
            a4 = all(amp[level][1] == "-1" for level in ("colour_1", "colour_2", "colour_3", "upper", "lower"))
    a2_parts = {"T1_all_12_ports_read_minus_one":
                    t1["ports_where_the_lower_single_reads_minus_one_after_one_full_turn"] == 12,
                "T2_all_118_lifts_read_minus_one": t2["lifts_reading_minus_one"] == t2["lifts_read"] == 118,
                "T3_all_12_ports_read_minus_one":
                    all(x == "-1" for x in t3["lower_c_after_the_full_exposure_by_port"])}
    a2 = all(a2_parts.values())
    relifts = d["charge_keeping_half_turn_relifted_by_the_45deg_exposure"]
    a3 = bool(relifts) and all(r["amplitude_after_1_and_2_half_turns"]["lower"][1] == "-1" for r in relifts)
    c06 = (j["ports_where_it_reads_plus_half_and_minus_half_on_the_weak_pair"] == 12
           and all(x in ("1/2 + 1/2*sqrt(5)", "-1/2 - 1/2*sqrt(5)")
                   for x in j["trace_of_the_weak_block_of_the_registered_vertex_turn"]))
    if a1 and a2 and a3 and a4:
        clause_a = "OUTCOME OF THE PROCESS"
    elif a1 and not (a2 and a3):
        clause_a = "DECLARED BY THE LIFT"
    elif a1:                      # a1, a2, a3 pass and a4 fails: a case the decision rule of prereg.json does not name
        clause_a = "READING ON THE WEAK PAIR ONLY"
    else:
        clause_a = "NOT SHOWN"
    # (b) counts only with a native reading on file that returns under the half turn: the six-ring record.
    native_return = all(F(x) == 0 for x in filed["six_ring_opposite_mismatch_thirds_updates_0_to_6"])
    b_supported = e["classification"] == "STATE-DEPENDENT" and native_return
    partial_07 = clause_a == "OUTCOME OF THE PROCESS" or b_supported
    return {"a1_reading_exists": a1, "a2_sign_belongs_to_the_turn": a2, "a2_parts": a2_parts,
            "a3_sign_survives_a_covariant_relift": a3, "a4_sign_on_the_load_one_levels": a4, "clause_a": clause_a, "b_half_turn": e["classification"],
            "b_native_reading_on_file_returns_under_the_half_turn": native_return,
            "c06_half_unit": c06,
            "row_07_local_grade_the_record_proposes": "Partial" if partial_07 else "Open",
            "row_06_local_grade_the_record_proposes": "Partial" if c06 else "Open"}


def on_file():
    """Readings of filed receipts that the assessment cites, each with the SHA-256 of its file."""
    data = {k: json.loads((ROOT / p).read_bytes()) for k, p in ON_FILE.items()}
    panels = {p["control"]: p["x_plus_minus"] for p in data["junction"]["path_meter"]["panels"]
              if p["moving_ports"] == [5, 5] and p["route"] == "tree" and p["clock"] == "stopped"}
    tree = next(c for c in data["junction"]["cases"] if c["name"] == "tree" and c["schedule"] == "stopped")
    kernel = data["exchange_kernel"]
    weak = data["weak_lift"]
    turn = data["six_ring"]["turn"]
    return {"sha256": {p: sha(p) for p in ON_FILE.values()},
            "junction_exchange_of_two_lower_singles_field_held": {
                "changed_seam_and_face_readings": [tree["output"]["changed_electric"],
                                                  tree["output"]["changed_magnetic"]],
                "sharp_overlap": tree["sharp_overlap"],
                "bright_dark_counts": panels["native"],
                "with_a_calibrated_path_minus": panels["added_path_minus"],
                "with_a_retained_origin_marker": panels["retained_origin_marker"],
                "shots": data["junction"]["path_meter"]["shots_per_basis_and_panel"]},
            "booked_exchange_terms_checked_and_distinct_amplitudes": [
                kernel["swap_terms_checked"], kernel["material_amplitude_census"]["distinct_amplitudes"]],
            "negative_material_terms": len(kernel["material_amplitude_census"]["negative_repair_terms"]),
            "field_held_junction_kernel_entries": [
                kernel["overlap_kernels"]["tree, field held"]["nonzero_entries"],
                kernel["overlap_kernels"]["tree, field held"]["entries"]],
            "cell_rechart_two_orders_of_perpendicular_half_turns": {
                "geometric_columns": data["cell_rechart"]["local_cell_rechart"][
                    "geometric_XY_versus_YX_on_every_signed_column"],
                "weak_code_on_the_lower_single": data["cell_rechart"]["local_cell_rechart"][
                    "weak_XY_versus_YX_on_lower"],
                "charge_thirds_after_the_first_half_turn": data["cell_rechart"]["local_cell_rechart"][
                    "weak_charge_after_first_half_turn_thirds"]},
            "charge_keeping_lifts_of_120": data["charge_keeping"]["charge_keeping_subgroup"][
                "lifts_keeping_the_lower_line"],
            "weak_lift_record": {"weak_analyzer_degrees_per_turn_of_72": weak["weak_analyzer_angle_degrees_per_turn"],
                                 "measured_ratio": weak["fixed_analyzer_simulated_ratio"],
                                 "joint_99_interval": weak["ratio_interval_joint_99"],
                                 "weak_ratio_exact": weak["weak_flip_ratio_2_to_1_exact"],
                                 "spin_half_ratio_exact": weak["spatial_spin_half_flip_ratio_2_to_1_exact"]},
            "six_ring_opposite_mismatch_thirds_updates_0_to_6": turn["opposed_signed_mismatch_thirds"],
            "six_ring_controls_opposite_mismatch": {k: v["opposite_mismatch"] for k, v in turn["controls"].items()},
            "booked_transport_two_orders_plus_one_of": [
                data["sky_turn"]["part2_identity_words"]["opposite_orders_of_perpendicular_half_turns"][
                    "same_address_both_orders_amplitudes_one"],
                data["sky_turn"]["part2_identity_words"]["opposite_orders_of_perpendicular_half_turns"][
                    "pairs_x_ports"]],
            "paired_weak_signs_level_202": data["paired_signs"]["level202_added_meter_readings"],
            "paired_weak_signs_exact_native_and_phase_reversed": [
                data["paired_signs"]["exact_observer_probabilities"]["native"]["opposite_sign"],
                data["paired_signs"]["exact_observer_probabilities"]["phase_reversal"]["opposite_sign"]]}


def report():
    assert preregistration_sha256() == PREREG_SHA256, "prereg.json differs from the registered text"
    cell = Cell()
    t1 = reading_t1(cell)
    t2, half_turns = reading_t2(cell)
    t3 = reading_t3(cell)
    f, keeping = reading_f(cell, half_turns)
    central = next(w for g, words in cell.rows if g == IDENT for w in words if w)
    d = reading_d(cell, keeping, central)
    e = reading_e(cell)
    j = reading_j(cell)
    filed = on_file()
    return {"release": RELEASE, "release_data_read": False, "seed": None,
            "preregistration_sha256": PREREG_SHA256,
            "inputs_sha256": {p: sha(p) for p in INPUTS},
            "arithmetic": "exact in the field of twentieth roots of unity; one float comparison in K3",
            "T1_registered_two_pulse_family": t1, "T2_powers_of_the_certificate_lifts": t2,
            "T3_one_exposure_of_the_registered_generator": t3, "F_fixed_charge": f,
            "D_port_sum_and_relift": d, "E_half_sky_turn": e, "J_generator_of_the_registered_turn": j,
            "P_planted_record_along_the_same_words": reading_p(cell, keeping),
            "controls": controls(cell, t1, t2, f), "criteria": criteria(t1, t2, t3, f, d, e, j, filed),
            "records_on_file": filed}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="store the receipt")
    mode.add_argument("--verify", action="store_true", help="recompute and compare with the receipt; writes nothing")
    args = parser.parse_args()
    result = report()
    if args.write:
        OUT.write_text(json.dumps(result, indent=1, allow_nan=False, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"Wrote {OUT.name}.")
    else:
        if not matches(OUT, result):
            raise SystemExit("The recomputed readings differ from turn-sign.json")
        print("Verified the full-turn readings of the registered one-cell code against turn-sign.json.")
