"""What the seam register does to matter records on coherent copies with the seam unread.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/seam_register.py

(i)   The registered joint meter of a strict birth (openwave/row_04/flux_phase.py, linked from the
      specification as "Joint phase comparison") gives the same outcome law for every incoming flux.
(ii)  Seam potential from records. The running sum A_n = -h (E_0 + ... + E_{n-1}) of each seam's own signed
      readings, taken just before each face step, has the registered face value as its circulation, with
      sources present.
(iii) E1. One -e single is carried around the same cell face twice. Each transport is selected by its own
      control bit and read against "parked" by a reader with every seam and face unread. The two readers
      compare their bits.
(iv)  E3. S prepares the seam register of the face as two circulation words with relative phase theta
      (forward, reversed) or as one sharp word (blank). P and R run the path-meter transport with every seam
      and face unread. The two-word preparation is commissioned.
(v)   E2. Two weak pairs are born one after the other on the same seam, each read by the registered X
      analyzers with the seam unread. The observers of the two pairs compare their "opposite or equal" bits. On
      the cell seam 0-1 and on the registered face-free strict seam 1-3 of the Level 1 sphere, for three
      incident seam values and with face steps between the births. The second birth needs a second double and
      vacancy booked onto the seam; the registered primary Book admits one strict write per owner.
Writes seam-register.json beside this file.
"""
import os
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

import sympy as sp  # noqa: E402

from alternatives import (  # noqa: E402
    DOUBLE, H, VACANT, WEAK_DOWN, WEAK_UP, Limb, cell_chart, clone, install, op_repair, op_step, op_swap, start,
    word,
)
from level1_chart import load  # noqa: E402
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_04.flux_phase import strict_birth_comparison  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_04.free_meter import effects as registered_effects  # noqa: E402
from result_file import (  # noqa: E402
    ARCHIVE, CARRIER, LAW, MANIFEST, NATIVE_INPUTS, SEED, STRICT_WRITE, header, write,
)

JOINT_METER = "model/candidate_laws/reciprocal_seam/openwave/row_04/flux_phase.py"
X_ANALYZER = "model/candidate_laws/reciprocal_seam/openwave/row_04/free_meter.py"
out = header([ARCHIVE, MANIFEST, LAW, STRICT_WRITE, CARRIER, NATIVE_INPUTS, JOINT_METER, X_ANALYZER], seed=SEED)
cell = cell_chart()

# ---------------------------------------------------------------- (i) registered joint meter
panels = {}
for left, right in ((DOUBLE, VACANT), (VACANT, DOUBLE)):
    reference = None
    fluxes = (0, 3, -3, 17, -1, 6000)
    for flux in fluxes:
        written = ((t.collar, (t.left, t.right, t.flux), t.amplitude) for t in repair_terms(left, right, flux))
        panel = strict_birth_comparison((left, right, flux), CHARGE_THIRDS, written)
        law = {arm: panel[arm] for arm in ("joint", "phase_reversed", "material_only")}
        weights = sorted(panel["sharp_flux_weights"].values())
        if reference is None:
            reference = (law, weights)
        assert (law, weights) == reference, (left, right, flux)
    panels[f"{left},{right}"] = {"incoming_fluxes_thirds": list(fluxes),
                                 "opposite_X_joint": reference[0]["joint"]["X"]["opposite"],
                                 "opposite_X_material_only": reference[0]["material_only"]["X"]["opposite"]}
out["i_registered_joint_meter"] = {"result": "same outcome law at every incoming flux", "panels": panels}
# The X analyzer used in E2 below is the registered one: its two effects on the weak pair of levels are the
# projectors on (upper + r lower)/sqrt2, r = +1, -1.
minus, outside, plus = next(registered_effects())
weak = [WEAK_UP, WEAK_DOWN]
for effect, r in ((plus, 1), (minus, -1)):
    block = effect[weak][:, weak]
    assert (abs(block - [[0.5, 0.5 * r], [0.5 * r, 0.5]]) < 1e-15).all()
    assert abs(effect).sum() == abs(block).sum()
out["i_registered_joint_meter"]["x_analyzer_of_E2_equals_registered_effects"] = True

# ---------------------------------------------------------------- (ii) running-sum potential
C = cell.curl_matrix()
field = cell.field({(0, 5): -3})
stocks = dict.fromkeys(cell.ports, WEAK_UP)
stocks[0], stocks[1] = DOUBLE, VACANT
state = start(cell, stocks, field)
checks = 0
program = ["step", ("repair", 0, 1), "step", ("swap", 1, 7), "step", "step", ("swap", 7, 0), "step",
           ("swap", 0, 1), "step", "step", "step"]
running = [[F(0)] * len(cell.edges) for _ in range(4)]
for item in program:
    if item == "step":
        for i, L in enumerate(state):
            E, _ = word(cell, L.field)
            running[i] = [a - H * e for a, e in zip(running[i], E, strict=True)]
        state = op_step(state)
        for i, L in enumerate(state):
            _, B = word(cell, L.field)
            curl = tuple(sum(C[s][f] * running[i][s] for s in range(len(cell.edges))) for f in range(len(cell.faces)))
            assert curl == B, "the face value is not the circulation of the running sum"
            checks += len(B)
    elif item[0] == "repair":
        state = op_repair(state, item[1], item[2])
        running = [list(running[0]) for _ in state]
    else:
        state = op_swap(state, item[1], item[2])
out["ii_running_sum_potential"] = {
    "definition": "A_n(seam) = -h * sum of that seam's signed readings taken just before each face step",
    "face_values_compared": checks, "terms": len(state),
    "result": "circulation of A equals the registered face value on every face, every term, after every step",
}

# ---------------------------------------------------------------- shared tools


def joint_bits(state, bits):
    """Joint law of X readings of the listed control bits with every seam and face unread."""
    groups = {}
    for L in state:
        key = (tuple(sorted(L.stocks.items())), L.collars, word(cell, L.field))
        groups.setdefault(key, {})[L.ctrl] = groups.setdefault(key, {}).get(L.ctrl, 0) + L.amp
    law = {}
    for signs in product((1, -1), repeat=bits):
        total = 0
        for column in groups.values():
            amp = sum(a * sp.prod([s ** c for s, c in zip(signs, ctrl, strict=True)]) for ctrl, a in column.items())
            total += sp.expand_complex(amp * sp.conjugate(amp))
        law[signs] = sp.simplify(sp.expand_complex(total / 2 ** bits))
    assert sp.simplify(sum(law.values()) - 1) == 0
    return law


face = (0, 1, 7)
loop = [(1, 7), (7, 0), (0, 1)]
prepared = {(0, 5): -3, (0, 1): 3}
single = dict.fromkeys(cell.ports, WEAK_UP)
single[1] = WEAK_DOWN

# ---------------------------------------------------------------- (iii) E1
e1 = {}
for label, between in (("no face step between the two transports", ()),
                       ("one face step between", ("step",)),
                       ("one face step and its inverse between", ("step", "unstep")),
                       ("three face steps between", ("step",) * 3)):
    base = cell.field(prepared)
    state = [Limb(sp.Rational(1, 2), dict(single), (), clone(base), (c1, c2)) for c1 in (0, 1) for c2 in (0, 1)]
    for x, y in loop:
        state = op_swap(state, x, y, when=lambda L: L.ctrl[0] == 1)
    for item in between:
        state = op_step(state, inverse=item == "unstep")
    for x, y in loop:
        state = op_swap(state, x, y, when=lambda L: L.ctrl[1] == 1)
    law = joint_bits(state, 2)
    e1[label] = {"P_both_readers_equal": str(law[1, 1] + law[-1, -1]),
                 "P_each_reader_bright": [str(law[1, 1] + law[1, -1]), str(law[1, 1] + law[-1, 1])]}
out["iii_E1_one_single_carried_twice_around_one_face"] = e1

# ---------------------------------------------------------------- (iv) E3
e3 = {}
delta = cell.loop_word(face, 3)
theta = sp.pi / 3
for label, phase in (("forward", theta), ("blank", None), ("reverse", -theta)):
    for wait in (0, 1):
        base = cell.field(prepared)
        if phase is None:
            fields = [(sp.Integer(1), base)]
        else:
            fields = [(sp.sqrt(2) / 2, base), (sp.sqrt(2) / 2 * sp.exp(sp.I * phase), install(cell, clone(base), delta))]
        state = [Limb(a * sp.sqrt(2) / 2, dict(single), (), clone(f), (c,)) for a, f in fields for c in (0, 1)]
        if wait:
            state = op_step(state)
        for x, y in loop:
            state = op_swap(state, x, y, when=lambda L: L.ctrl[0] == 1)
        law = joint_bits(state, 1)
        quad = joint_bits([Limb(L.amp * (sp.I if L.ctrl[0] else 1), L.stocks, L.collars, L.field, L.ctrl) for L in state], 1)
        e3[f"{label}, {'one face step before the transport' if wait else 'no face step'}"] = {
            "bright": str(sp.simplify(law[(1,)])), "quadrature": str(sp.simplify(quad[(1,)])),
            "quadrature_float": float(quad[(1,)])}
out["iv_E3_seam_phase_prepared_by_S"] = {"theta": "pi/3", "readings_matter_only": e3}

# ---------------------------------------------------------------- (v) E2


def read_x(state, port, tag):
    """Registered X analyzer on one weak stock, outcome kept as a classical record."""
    result = []
    for L in state:
        s = L.stocks[port]
        assert s in (WEAK_UP, WEAK_DOWN), "the analyzer was applied outside the weak pair"
        for r in (1, -1):
            c = F(1, 2) * (1 if s == WEAK_UP else r)            # <r|s> times the 1/sqrt2 of the outgoing state
            for nxt, sign in ((WEAK_UP, 1), (WEAK_DOWN, r)):
                st = dict(L.stocks)
                st[port] = nxt
                result.append(Limb(L.amp * c * sign, st, L.collars + ((tag, r),), L.field, L.ctrl))
    return result


def merge(chart, state):
    groups = {}
    for L in state:
        key = (tuple(sorted(L.stocks.items())), L.collars, word(chart, L.field))
        groups[key] = groups.get(key, 0) + L.amp
    return groups


def e2(chart, a, b, spare_double, spare_vacancy, background, seam_value, steps_between):
    stocks = dict(background)
    stocks[a], stocks[b], stocks[spare_double], stocks[spare_vacancy] = DOUBLE, VACANT, DOUBLE, VACANT
    field = chart.field({tuple(sorted((a, b))): seam_value if a < b else -seam_value})
    state = [Limb(F(1), stocks, (), field, None)]
    state = op_repair(state, a, b)
    state = [Limb(F(str(L.amp)), L.stocks, tuple(c for c in L.collars), L.field, None) for L in state]
    state = read_x(read_x(state, a, "pair 1 at a"), b, "pair 1 at b")
    for L in state:                                  # every term owns its field before it evolves
        L.field = clone(L.field)
    for _ in range(steps_between):
        state = op_step(state)
    state = op_swap(state, a, spare_double)
    state = op_swap(state, b, spare_vacancy)
    state = op_repair(state, a, b)
    state = read_x(read_x(state, a, "pair 2 at a"), b, "pair 2 at b")
    law = {}
    for (_, records, _), amp in merge(chart, state).items():
        r = dict(x for x in records if isinstance(x[0], str))
        s1 = r["pair 1 at a"] * r["pair 1 at b"]
        s2 = r["pair 2 at a"] * r["pair 2 at b"]
        amp = sp.Rational(str(amp))                   # exact: every factor is a signed power of one half
        law[s1, s2] = law.get((s1, s2), 0) + amp * amp
    assert sum(law.values()) == 1, sum(law.values())
    return law


def e2_summary(law):
    return {"P_pair_1_opposite": str(law[-1, 1] + law[-1, -1]), "P_pair_2_opposite": str(law[1, -1] + law[-1, -1]),
            "P_the_two_bits_agree": str(law[1, 1] + law[-1, -1])}


e2_out = {"cell seam (0, 1), spare double at 10, spare vacancy at 8": {},
          "Level 1 registered strict seam (1, 3), face-free, spare double at 18, vacancy of owner 0": {}}
bg_cell = dict.fromkeys(cell.ports, WEAK_UP)
for value, steps in product((0, 3, -3), (0, 1, 2)):
    e2_out["cell seam (0, 1), spare double at 10, spare vacancy at 8"][f"seam value {value}, {steps} face steps between"] = \
        e2_summary(e2(cell, 0, 1, 10, 8, bg_cell, value, steps))
L1 = load()
sphere = L1["chart"]
assert (1, 3) in L1["face_free_seams"] and L1["loads"][1] == 2 and L1["loads"][3] == 0 and L1["loads"][0] == 0
bg_sphere = {o: (VACANT if n == 0 else DOUBLE if n == 2 else WEAK_UP) for o, n in enumerate(L1["loads"])}
for value, steps in product((0, 3, -3), (0, 1, 2)):
    e2_out["Level 1 registered strict seam (1, 3), face-free, spare double at 18, vacancy of owner 0"][
        f"seam value {value}, {steps} face steps between"] = e2_summary(e2(sphere, 1, 3, 18, 0, bg_sphere, value, steps))
out["v_E2_two_pairs_on_one_seam"] = e2_out
print(write("seam-register.json", out), end="")
