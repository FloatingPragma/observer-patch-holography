"""A charge -e carried around one face as two alternatives that recombine, at three settings of the face.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/interference.py

Observers. S sets the incident seam word before the run: one unit of e circulating forward around the face,
blank, or one unit reversed, and waits one registered face step. P holds the charge in two alternatives. R
recombines them and records one bit, in phase and in quadrature (a quarter turn on one alternative).

Carriers: one cell with the face (0, 1, 7), and the complete Level 1 sphere of the registered run with its
smallest enrolled closed route (1, 18, 28, 66, 25).

Designs. Every transport is the registered booked full exchange. Every wait is the registered face step with
h = 1/3, applied to the sharp word of every term with its amplitude unchanged (the declared coherent extension
at unit weight), one step before P starts and one between consecutive operations.
  D1  native pair. The registered strict birth splits the charge between the two ends of its seam.
      Unconditional exchanges carry the lower single of alternative 0 once around the face and take the lower
      single of alternative 1 one seam out and back. R compares opposite against equal X signs.
  D2  path meter. A control bit selects "carried once around the face" or "parked". The herald word of the
      parked single lies on a seam of the face and adds to its circulation.
  D3  delayed crossing. A control bit selects "cross one seam at once" or "cross it one face step later". Cell:
      seam 1-7, which lies in two faces. Level 1: seam 0-3, the lowest enrolled seam that lies in no face.
Readers of R:
  matter   every seam and face register unread (the convention of the registered terminal reader).
  birth    the pair together with its birth seam, exchanged with the birth shift (D1 only).
  joint    the pair or control bit together with every seam and face register, exchanged with the translation
           programmed on the blank run and used unchanged at the other two settings.
Controls:
  C1  planted link phase exp(i alpha) per third of e per traversed seam of the route, on a ladder of loop
      phases. The joint reader has to return (1 + cos theta)/2 and (1 +- sin theta)/2.
  C2  planted gradient phase with no circulation: R has to stay at its null.
  C4  an unread copy of the alternative: R has to read one half.
  Changed weight (declared here, outside the specification). Every face step multiplies the amplitude of each
      term by exp(-i (h/2) |E|^2) of its own seam word, the electric term of a lattice gauge theory in the
      electric basis. No sharp record changes. Run for the delayed crossing on the face-free seam, where the
      two alternatives end on one word and the matter reader has full contrast.
  One-sided face step (scope control). On one triangular face the registered step acts on one alternative
      only. This lies outside the translation statement, and the matter reader has to tell a circulating
      incident word from a blank one.
Writes interference.json beside this file.
"""
import os
import sys
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

import sympy as sp  # noqa: E402

from alternatives import (  # noqa: E402
    DOUBLE, H, VACANT, WEAK_DOWN, WEAK_UP, Chart, Limb, branch_shift, cell_chart, clone, ctrl_index, interfere,
    is_zero, op_repair, op_step, op_swap, pair_index, start, sub, word,
)
from level1_chart import load, smallest_route  # noqa: E402
from result_file import (  # noqa: E402
    ARCHIVE, CARRIER, LAW, MANIFEST, NATIVE_INPUTS, SEED, STRICT_WRITE, header, write,
)

SETTINGS = {"forward": 1, "blank": 0, "reverse": -1}
I = sp.I


def s(x):
    """Exact closed form as text. No numerical simplification is applied."""
    return str(sp.simplify(x))


def incident(chart, base, cycle, k, extra=None):
    """Seam word of the preparation: `base`, plus k units of e circulating around `cycle`, plus an optional
    declared value on single seams. One registered step follows, so the enclosed face holds a nonzero value
    when P starts."""
    w = dict(base)
    for e, v in chart.loop_word(cycle, 3 * k).items():
        w[e] = w.get(e, 0) + v
    for e, v in (extra or {}).items():
        w[e] = w.get(e, 0) + v * k
    field = chart.field(w)
    field.step(H)
    return field


def plate(state, index_of):
    """Second quadrature: a quarter turn on alternative 1."""
    out = []
    for L in state:
        tagged = index_of(L)
        amp = L.amp * I if tagged is not None and tagged[0] == 1 else L.amp
        out.append(Limb(amp, L.stocks, L.collars, L.field, L.ctrl))
    return out


def copy_bit(state, index_of):
    """C4: an unread register holds a copy of the alternative."""
    return [Limb(L.amp, L.stocks, L.collars + (("copy", index_of(L)[0]),), L.field, L.ctrl) for L in state]


# ------------------------------------------------------------------ designs

def run_d1(chart, field, a, b, transports, alpha=None):
    """a holds the double, b the vacancy. `transports` is the list of booked exchanges."""
    stocks = dict(BACKGROUND[chart])
    stocks[a], stocks[b] = DOUBLE, VACANT
    state = op_repair(start(chart, stocks, field), a, b)
    for x, y in transports:
        state = op_step(state)
        state = op_swap(state, x, y, alpha=alpha)
    return op_step(state)


def electric_word_phase(field):
    """Exponent of the changed weight: minus (h/2) times the sum of squared seam values of the word."""
    return -H / 2 * sum(value * value for value in field._flux.values())


def run_ctrl(chart, field, stocks, program, alpha=None, phase=None):
    """Path-meter designs. `program` is a list of ("step",) and ("swap", x, y, ctrl) items."""
    half = sp.sqrt(2) / 2
    state = [Limb(half, dict(stocks), (), clone(field), 0), Limb(half, dict(stocks), (), clone(field), 1)]
    for item in program:
        if item[0] == "step":
            state = op_step(state, phase=phase)
        else:
            _, x, y, ctrl = item
            state = op_swap(state, x, y, alpha=alpha, when=lambda L, c=ctrl: L.ctrl == c)
    return state


def readings(chart, state, index_of, sign, shift, birth=None):
    out = {}
    quad = plate(state, index_of)
    out["matter"] = [s(interfere(chart, state, index_of, sign)[0]), s(interfere(chart, quad, index_of, sign)[0])]
    if birth is not None:
        seam, value = birth
        dE = tuple(value if e == seam else 0 for e in chart.edges)
        b_shift = (dE, tuple(0 for _ in chart.faces))
        mask = ({chart.eindex[seam]}, set())
        out["birth"] = [s(interfere(chart, state, index_of, sign, b_shift, mask)[0]),
                        s(interfere(chart, quad, index_of, sign, b_shift, mask)[0])]
    out["joint"] = [s(interfere(chart, state, index_of, sign, shift)[0]),
                    s(interfere(chart, quad, index_of, sign, shift)[0])]
    return out


def added_readings(chart, state, field, steps):
    """What the operations of P add to every seam and face reading of the freely evolved field."""
    free = clone(field)
    for _ in range(steps):
        free.step(H)
    base = word(chart, free)
    return [sub(word(chart, L.field), base) for L in state]


# ------------------------------------------------------------------ carriers
cell = cell_chart()
L1 = load()
sphere = L1["chart"]
route = smallest_route(L1)                         # (1, 18, 28, 66, 25)
home = {o: (VACANT if n == 0 else DOUBLE if n == 2 else WEAK_UP) for o, n in enumerate(L1["loads"])}
BACKGROUND = {cell: dict.fromkeys(cell.ports, WEAK_UP), sphere: dict(home)}
for owner in (28, 18, 1):                           # declared matched copy: neutral upper singles on the route
    BACKGROUND[sphere][owner] = WEAK_UP
free_seam = min(L1["face_free_seams"])              # lowest face-free enrolled seam, fixed by rule

CASES = {
    "one cell, face (0, 1, 7)": {
        "chart": cell, "cycle": (0, 1, 7), "base": {(0, 5): -3},
        "d1": {"a": 0, "b": 1, "transports": [(1, 7), (7, 0), (0, 1), (7, 0)]},
        "d1_reversed": {"a": 1, "b": 0, "transports": [(0, 7), (7, 1), (1, 0), (7, 1)]},
        "d2": {"at": 1, "partner": 0, "birth_seam": ((0, 1), 3), "loop": [(1, 7), (7, 0), (0, 1)]},
        "d3": {"at": 1, "to": 7, "seam_value": None},
    },
    "Level 1 sphere, route (1, 18, 28, 66, 25)": {
        "chart": sphere, "cycle": route, "base": {},
        "d1": {"a": 25, "b": 66, "transports": [(66, 28), (28, 18), (18, 1), (1, 25), (25, 66), (1, 25)]},
        "d1_reversed": {"a": 66, "b": 25, "transports": [(25, 1), (1, 18), (18, 28), (28, 66), (66, 25), (28, 66)]},
        "d2": {"at": 66, "partner": 25, "birth_seam": ((25, 66), 3),
               "loop": [(66, 28), (28, 18), (18, 1), (1, 25), (25, 66)]},
        "d3": {"at": free_seam[0], "to": free_seam[1], "seam_value": {free_seam: 3}},
    },
}
LADDER = (("1/6 turn", sp.Rational(1, 6)), ("1/60 turn", sp.Rational(1, 60)), ("1/360 turn", sp.Rational(1, 360)),
          ("1/3600 turn", sp.Rational(1, 3600)), ("2^-20 turn", sp.Rational(1, 2 ** 20)))

out = {**header([ARCHIVE, MANIFEST, LAW, STRICT_WRITE, CARRIER, NATIVE_INPUTS], seed=SEED),
       "settings": SETTINGS, "step": str(H), "cases": {}}
for title, case in CASES.items():
    chart, cycle, base = case["chart"], case["cycle"], case["base"]
    report = {"face_value_thirds_at_start": {}, "D1": {}, "D2": {}, "D3": {}}
    fields = {name: incident(chart, base, cycle, k) for name, k in SETTINGS.items()}
    report["face_value_thirds_at_start"] = {n: str(f._magnetic[cycle]) for n, f in fields.items()}
    n_route = len(cycle)

    # ---------------- D1 native pair
    d1 = case["d1"]
    a, b = d1["a"], d1["b"]
    idx1 = pair_index(a, b)
    born = op_repair(start(chart, {**BACKGROUND[chart], a: DOUBLE, b: VACANT}, clone(fields["blank"])), a, b)
    birth = (tuple(sorted((a, b))), branch_shift(chart, born, idx1)[0][chart.eindex[tuple(sorted((a, b)))]])
    report["D1"]["at_birth_no_transport"] = readings(chart, born, idx1, -1, branch_shift(chart, born, idx1), birth)
    runs = {n: run_d1(chart, clone(f), a, b, d1["transports"]) for n, f in fields.items()}
    shifts = {n: branch_shift(chart, st, idx1) for n, st in runs.items()}
    assert len(set(shifts.values())) == 1, "the field difference of the alternatives depends on S"
    shift = shifts["blank"]
    report["D1"]["registers_that_distinguish_the_alternatives"] = {
        "seams": sum(map(bool, shift[0])), "faces": sum(map(bool, shift[1]))}
    report["D1"]["readings_opposite_X_and_quadrature"] = {
        n: readings(chart, st, idx1, -1, shift, birth) for n, st in runs.items()}
    steps_total = len(d1["transports"]) + 1
    added = {n: added_readings(chart, st, fields[n], steps_total) for n, st in runs.items()}
    assert added["forward"] == added["blank"] == added["reverse"]
    report["D1"]["added_seam_and_face_readings_equal_for_all_settings"] = True
    matter = {n: [(L.amp, L.matter()) for L in st] for n, st in runs.items()}
    assert matter["forward"] == matter["blank"] == matter["reverse"]
    report["D1"]["matter_terms_equal_for_all_settings"] = True

    # The same design with the strict mark of the birth reversed (double and vacancy exchanged): the signed
    # collar circulation of the enclosed face changes sign.
    rv = case["d1_reversed"]
    ra, rb = rv["a"], rv["b"]
    idxr = pair_index(ra, rb)
    runs_r = {n: run_d1(chart, clone(f), ra, rb, rv["transports"]) for n, f in fields.items()}
    shift_r = branch_shift(chart, runs_r["blank"], idxr)
    assert all(branch_shift(chart, st, idxr) == shift_r for st in runs_r.values())

    def signed_marks(state):
        return sorted({(mark[1] if x < y else -mark[1]) for L in state for (x, y), mark in L.collars})

    report["D1"]["collar_reversed"] = {
        "signed_collar_contrast_on_the_birth_seam": {"as_registered": signed_marks(runs["blank"]),
                                                     "reversed": signed_marks(runs_r["blank"])},
        "readings_opposite_X_and_quadrature": {n: readings(chart, st, idxr, -1, shift_r) for n, st in runs_r.items()},
    }

    # C1 planted link phase on the transports, ladder of loop phases
    circulation = 3 * n_route                       # thirds written around the route by one unit e
    ladder = {}
    for label, turns in LADDER:
        theta = 2 * sp.pi * turns
        alpha = chart.loop_word(cycle, theta / circulation)
        st = run_d1(chart, clone(fields["blank"]), a, b, d1["transports"], alpha=alpha)
        assert branch_shift(chart, st, idx1) == shift
        r = readings(chart, st, idx1, -1, shift, birth)
        got = [sp.sympify(v) for v in r["joint"]]
        # in phase (1 + cos theta)/2; in quadrature (1 +- sin theta)/2, the sign is the sense of travel
        assert abs(sp.N(got[0] - (1 + sp.cos(theta)) / 2, 60)) < sp.Float(10) ** -50, (label, r)
        assert abs(sp.N(abs(got[1] - sp.Rational(1, 2)) - sp.sin(theta) / 2, 60)) < sp.Float(10) ** -50, (label, r)
        ladder[label] = {"loop_phase_rad": str(sp.N(theta, 12)), "joint": [str(sp.N(v, 15)) for v in got],
                         "joint_minus_null": [str(sp.N(got[0] - 1, 6)), str(sp.N(got[1] - sp.Rational(1, 2), 6))],
                         "matter": r["matter"]}
    report["D1"]["C1_planted_link_phase"] = ladder
    # C2 planted gradient phase
    chi = {p: (7 * p * p + 3 * p) % 11 for p in chart.ports}
    gradient = {e: sp.pi * sp.Rational(chi[e[1]] - chi[e[0]], 23) for e in chart.edges}
    st = run_d1(chart, clone(fields["blank"]), a, b, d1["transports"], alpha=gradient)
    report["D1"]["C2_planted_gradient_phase"] = readings(chart, st, idx1, -1, shift, birth)
    # C4 unread copy
    report["D1"]["C4_unread_copy_joint"] = s(interfere(chart, copy_bit(runs["blank"], idx1), idx1, -1, shift)[0])

    # ---------------- D2 path meter: carried around the face against parked
    d2 = case["d2"]
    seam, value = d2["birth_seam"]
    base2 = dict(base)
    base2[seam] = base2.get(seam, 0) + value        # the herald word of the lower single at d2["at"]
    stocks2 = dict(BACKGROUND[chart])
    stocks2[d2["at"]], stocks2[d2["partner"]] = WEAK_DOWN, WEAK_UP
    program = []
    for x, y in d2["loop"]:
        program += [("step",), ("swap", x, y, 1)]
    program += [("step",)]
    fields2 = {n: incident(chart, base2, cycle, k) for n, k in SETTINGS.items()}
    report["D2"]["face_value_thirds_at_start"] = {n: str(f._magnetic[cycle]) for n, f in fields2.items()}
    runs = {n: run_ctrl(chart, f, stocks2, program) for n, f in fields2.items()}
    for st in runs.values():
        assert st[0].stocks == st[1].stocks == stocks2, "the carried single did not return"
    shifts = {n: branch_shift(chart, st, ctrl_index) for n, st in runs.items()}
    assert len(set(shifts.values())) == 1 and not is_zero(shifts["blank"])
    shift = shifts["blank"]
    report["D2"]["registers_that_distinguish_the_alternatives"] = {
        "seams": sum(map(bool, shift[0])), "faces": sum(map(bool, shift[1]))}
    report["D2"]["readings_bright_and_quadrature"] = {
        n: readings(chart, st, ctrl_index, +1, shift) for n, st in runs.items()}
    ladder = {}
    for label, turns in (LADDER[0], LADDER[2], LADDER[4]):
        theta = 2 * sp.pi * turns
        alpha = chart.loop_word(cycle, theta / circulation)
        st = run_ctrl(chart, fields2["blank"], stocks2, program, alpha=alpha)
        r = readings(chart, st, ctrl_index, +1, shift)
        got = [sp.sympify(v) for v in r["joint"]]
        ladder[label] = {"joint": [str(sp.N(v, 15)) for v in got],
                         "joint_minus_null": [str(sp.N(got[0] - 1, 6)), str(sp.N(got[1] - sp.Rational(1, 2), 6))],
                         "matter": r["matter"]}
    report["D2"]["C1_planted_link_phase"] = ladder
    st = run_ctrl(chart, fields2["blank"], stocks2, program, alpha=gradient)
    report["D2"]["C2_planted_gradient_phase"] = readings(chart, st, ctrl_index, +1, shift)
    report["D2"]["C4_unread_copy_joint"] = s(interfere(chart, copy_bit(runs["blank"], ctrl_index), ctrl_index, +1, shift)[0])

    # ---------------- D3 delayed crossing of one seam
    d3 = case["d3"]
    x, y = d3["at"], d3["to"]
    stocks3 = dict(BACKGROUND[chart])
    stocks3[x], stocks3[y] = WEAK_DOWN, WEAK_UP
    program = [("swap", x, y, 0), ("step",), ("swap", x, y, 1), ("step",)]
    fields3 = {n: incident(chart, base, cycle, k, extra=d3["seam_value"]) for n, k in SETTINGS.items()}
    crossed = tuple(sorted((x, y)))
    report["D3"]["crossed_seam"] = list(crossed)
    report["D3"]["crossed_seam_in_a_face"] = crossed not in set(L1["face_free_seams"]) if chart is sphere else True
    report["D3"]["seam_value_thirds_at_start"] = {n: str(f.read(*crossed)) for n, f in fields3.items()}
    runs = {n: run_ctrl(chart, f, stocks3, program) for n, f in fields3.items()}
    shifts = {n: branch_shift(chart, st, ctrl_index) for n, st in runs.items()}
    assert len(set(shifts.values())) == 1
    shift = shifts["blank"]
    report["D3"]["registers_that_distinguish_the_alternatives"] = {
        "seams": sum(map(bool, shift[0])), "faces": sum(map(bool, shift[1]))}
    report["D3"]["readings_bright_and_quadrature"] = {
        n: readings(chart, st, ctrl_index, +1, shift) for n, st in runs.items()}
    if is_zero(shift):
        # Changed weight: the two alternatives end on one word, so the matter reader has full contrast.
        weighted = {n: run_ctrl(chart, f, stocks3, program, phase=electric_word_phase) for n, f in fields3.items()}
        for n, st in weighted.items():
            assert [(L.matter(), word(chart, L.field)) for L in st] == [(L.matter(), word(chart, L.field)) for L in runs[n]]
        matter = {n: [interfere(chart, st, ctrl_index, +1)[0], interfere(chart, plate(st, ctrl_index), ctrl_index, +1)[0]]
                  for n, st in weighted.items()}
        report["D3"]["changed_weight_electric_word_phase"] = {
            "factor_per_face_step": "exp(-i (h/2) * sum of squared seam values of the word of the term)",
            "sharp_records_unchanged": True,
            "matter": {n: [s(v) for v in pair] for n, pair in matter.items()},
            "matter_to_twelve_decimals": {n: [f"{float(sp.N(v, 30)):.12f}" for v in pair] for n, pair in matter.items()},
        }
    out["cases"][title] = report

out["declared_preparation_level1"] = {
    "route": list(route), "neutral_upper_singles_installed_at": [28, 18, 1],
    "home_loads_on_route": {str(o): L1["loads"][o] for o in route},
    "face_free_seam_for_D3": list(free_seam),
    "D3_lower_single_installed_at": free_seam[0], "D3_upper_single_installed_at": free_seam[1],
    "home_loads_on_that_seam": {str(o): L1["loads"][o] for o in free_seam},
}

# ---------------- scope control: the registered face step on one alternative only, one triangular face
triangle = Chart(range(3), [(0, 1), (0, 2), (1, 2)], [(0, 1, 2)])
one_sided = {}
for name, k in SETTINGS.items():
    field = triangle.field(triangle.loop_word((0, 1, 2), 3 * k))
    half = sp.sqrt(2) / 2
    state = [Limb(half, dict.fromkeys(triangle.ports, WEAK_UP), (), clone(field), c) for c in (0, 1)]
    state = op_step(state, when=lambda L: L.ctrl == 1)
    one_sided[name] = {
        "matter": [s(interfere(triangle, state, ctrl_index, +1)[0]),
                   s(interfere(triangle, plate(state, ctrl_index), ctrl_index, +1)[0])]}
assert one_sided["blank"]["matter"] == ["1", "1/2"]
assert one_sided["forward"]["matter"] == one_sided["reverse"]["matter"] == ["1/2", "1/2"]
out["scope_control_face_step_on_one_alternative_only"] = {
    "chart": "one triangular face, three neutral upper singles, unit weight", **one_sided}

print(write("interference.json", out), end="")
