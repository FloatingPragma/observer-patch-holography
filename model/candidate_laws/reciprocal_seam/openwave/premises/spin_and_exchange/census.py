"""Representation census of the records of one Reciprocal Seam cell under the 120 signed rechartings (first method).

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/spin_and_exchange/census.py

Group: the 120 signed lifts of the registered vertex-turn words (lifts.py). Record spaces: the five-level code
(colour block, weak block, determinant double), port address, signed seams (collar orientation and electric flux),
oriented collar records, oriented faces, the slow band of thm:rank-three and the clock pair at port 0. Characters
are exact in Q(sqrt5). Also: the lifts that keep the charge -e line of the single, the identity-map word, the
fixed-analyzer ratio against the registered weak-lift record, the planted doublet of control (a) and the central
signs on the seven levels. Writes census.json beside this file.
"""
import hashlib
import json
import os
import sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
import lifts as L  # noqa: E402
from model.executable_model.carrier import CELL_SEAMS, cell  # noqa: E402
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS  # noqa: E402
from model.experiments.joined_seam.replay import WEAK_UP, WEAK_DOWN, DOUBLE  # noqa: E402

RELEASE = "20261203-electric-seams-v1"
WEAK_LIFT = "model/candidate_laws/reciprocal_seam/openwave/row_02/defect_comparison/electron_decision/spin_measurement/weak-lift.json"
INPUTS = ["model/candidate_laws/reciprocal_seam/coupled/gauge/atomic-rechart.json",
          "model/candidate_laws/reciprocal_seam/coupled/make_tables.py",
          "model/experiments/joined_seam/current_epoch.py",
          "model/executable_model/carrier.py",
          "model/candidate_laws/reciprocal_seam/electric.py",
          WEAK_LIFT]
S5 = L.S5
E = sp.expand
NAMES = ["1", "2", "2'", "3", "3'", "4", "4'", "5", "6"]


def canon(x):
    return E(sp.radsimp(E(x)))


def signed_seam_char(g):
    total = 0
    for a, b in CELL_SEAMS:
        ga, gb = g[a], g[b]
        if {ga, gb} == {a, b}:
            total += 1 if ga == a else -1
    return total


def face_char(g, faces):
    total = 0
    for f in faces:
        t = tuple(g[p] for p in f)
        if tuple(sorted(t)) == f:
            total += (-1) ** sum(x > y for i, x in enumerate(t) for y in t[i + 1:])
    return total


def directed_edge_char(g):
    return sum(1 for a, b in CELL_SEAMS for (x, y) in ((a, b), (b, a)) if (g[x], g[y]) == (x, y))


def main():
    v, w, rot, lifts = L.lifts()
    faces = cell().faces()
    assert len(faces) == 20
    # slow band projector of current_epoch.spatial_clock: frame^T frame / (4 |v|^2)
    slow = (v.T * v).applyfunc(lambda x: canon(x * (5 - S5) / 40))
    assert (slow * slow - slow).applyfunc(canon) == sp.zeros(12) and canon(slow.trace()) == 3
    lap = 5 * sp.eye(12)
    for a, b in CELL_SEAMS:
        lap[a, b] = lap[b, a] = -1
    assert (lap * slow - (5 - S5) * slow).applyfunc(canon) == sp.zeros(12)
    fast = (w.T * w).applyfunc(lambda x: canon(x * (5 + S5) / 40))
    assert (lap * fast - (5 + S5) * fast).applyfunc(canon) == sp.zeros(12)

    # clock pair at port 0: uniform mode and the slow-band projection of port 0 (current_epoch.spatial_clock)
    bright = 2 * slow[:, 0]
    assert canon((bright.T * bright)[0]) == 1
    keeps_pair = set()
    for e in lifts:
        g = e["map"]
        img = sp.Matrix([bright[g.index(p)] for p in range(12)])
        if (img - bright).applyfunc(canon) == sp.zeros(12, 1):
            keeps_pair.add(g)
    clock_pair = {"maps_fixing_bright_mode_pointwise": len(keeps_pair),
                  "all_fix_port_0": all(g[0] == 0 for g in keeps_pair)}

    rows = []
    for e in lifts:
        g = e["map"]
        perm = sp.zeros(12)
        for p in range(12):
            perm[g[p], p] = 1
        rows.append({
            "map": g, "word": e["word"], "weak": e["weak"], "colour": e["colour"],
            "chi_weak": canon(e["weak"].trace()), "chi_colour": canon(e["colour"].trace()),
            "det_weak": canon(e["weak"].det()), "ports": sum(g[p] == p for p in range(12)),
            "signed_seams": signed_seam_char(g),
            "unsigned_seams": sum(1 for a, b in CELL_SEAMS if {g[a], g[b]} == {a, b}),
            "directed_collars": directed_edge_char(g), "faces": face_char(g, faces),
            "slow_band": canon((perm * slow).trace()), "fast_band": canon((perm * fast).trace()),
        })
    # character table of 2I from the registered blocks and their Galois conjugates
    for r in rows:
        c2p, c3 = r["chi_weak"], r["chi_colour"]
        c2, c3p = canon(L.galois(c2p)), canon(L.galois(c3))
        r["table"] = {"1": 1, "2": c2, "2'": c2p, "3": c3, "3'": c3p, "4": canon(c2 * c2p),
                      "4'": canon(c2 * c3 - c2), "5": canon(c3 ** 2 - c3 - 1), "6": canon(c2 * c3p)}
    n = len(rows)

    def inner(f, h):
        return canon(sum(f(r) * sp.conjugate(h(r)) for r in rows) / n)

    gram = [[inner(lambda r, a=a: r["table"][a], lambda r, b=b: r["table"][b]) for b in NAMES] for a in NAMES]
    assert gram == [[1 if i == j else 0 for j in range(9)] for i in range(9)], gram

    def decompose(f):
        mult = {name: inner(f, lambda r, name=name: r["table"][name]) for name in NAMES}
        assert all(m.is_integer and m >= 0 for m in mult.values()), mult
        return {k: int(m) for k, m in mult.items() if m}

    zrow = next(r for r in rows if r["map"] == tuple(range(12)) and r["word"])
    erow = next(r for r in rows if r["map"] == tuple(range(12)) and not r["word"])

    def zsign(f):
        dim = f(erow)
        return str(canon(sp.Rational(1) * f(zrow) / dim))

    spaces = {
        "weak levels (charge 0 and -e)": lambda r: r["chi_weak"],
        "colour levels (charge +e/3)": lambda r: r["chi_colour"],
        "determinant double (charge -e)": lambda r: r["det_weak"],
        "port address (12)": lambda r: r["ports"],
        "collar orientation and seam flux, signed seams (30)": lambda r: r["signed_seams"],
        "unsigned seams (30)": lambda r: r["unsigned_seams"],
        "oriented collar records (60 directed seams)": lambda r: r["directed_collars"],
        "oriented faces (20)": lambda r: r["faces"],
        "slow band of thm:rank-three (5 - sqrt5)": lambda r: r["slow_band"],
        "conjugate band (5 + sqrt5)": lambda r: r["fast_band"],
        "clock pair orbit: uniform + slow band": lambda r: canon(1 + r["slow_band"]),
    }
    table = {name: {"decomposition": decompose(f), "full_turn_sign": zsign(f)} for name, f in spaces.items()}
    assert all(canon(r["slow_band"] - r["table"]["3"]) == 0 for r in rows)
    assert all(canon(r["chi_weak"] ** 2 - 1 - r["table"]["3'"]) == 0 for r in rows)
    assert all(canon(r["fast_band"] - r["table"]["3'"]) == 0 for r in rows)

    joint = {}
    for aname in ("port address (12)", "collar orientation and seam flux, signed seams (30)", "oriented faces (20)",
                  "oriented collar records (60 directed seams)", "slow band of thm:rank-three (5 - sqrt5)"):
        f = lambda r, fa=spaces[aname]: canon(r["chi_weak"] * fa(r))
        joint["weak levels x " + aname] = {"decomposition": decompose(f), "full_turn_sign": zsign(f)}

    def icls(r):
        g = r["map"]
        fixed = sum(g[p] == p for p in range(12))
        if fixed == 12:
            return "e"
        if fixed == 2:
            return "C5(72)" if canon(r["chi_colour"] - (1 + S5) / 2) == 0 else "C5^2(144)"
        return "C2" if all(g[g[p]] == p for p in range(12)) else "C3"
    classes = defaultdict(list)
    for r in rows:
        a = sp.N(r["table"]["2"] / 2)
        classes[(icls(r), "+" if a > 1e-12 else ("0" if abs(a) < 1e-12 else "-"))].append(r)
    class_rows = []
    for (ic, sgn), members in sorted(classes.items()):
        r0 = members[0]
        for r in members:
            assert all(canon(r["table"][nm] - r0["table"][nm]) == 0 for nm in NAMES)
        class_rows.append({"I_class": ic, "sign_of_scalar_part_in_2": sgn, "size": len(members),
                           "characters": {nm: str(r0["table"][nm]) for nm in NAMES},
                           "ports": r0["ports"], "signed_seams": r0["signed_seams"], "faces": r0["faces"],
                           "directed_collars": r0["directed_collars"]})
    assert len(class_rows) == 9

    # the charge -e line of the single: weak basis (WEAK_UP, WEAK_DOWN) = code levels 4, 5
    down = sp.Matrix([0, 1])
    assert CHARGE_THIRDS[WEAK_UP] == 0 and CHARGE_THIRDS[WEAK_DOWN] == -3 and CHARGE_THIRDS[DOUBLE] == -3
    preserving = [r for r in rows if E((r["weak"] * down)[0]) == 0]
    fixed_charge = {
        "lifts_keeping_the_lower_line": len(preserving),
        "maps": [list(m) for m in sorted({r["map"] for r in preserving})],
        "phases_on_lower": sorted(str(canon((r["weak"] * down)[1])) for r in preserving),
        "lifts_moving_part_of_the_lower_level_to_the_upper_level": sum(E((r["weak"] * down)[0]) != 0 for r in rows),
        "z_on_lower_line": str(canon((zrow["weak"] * down)[1])),
        "weak_lift_equals_galois_conjugate_on_charge_keeping_lifts": all(
            (r["weak"] - r["weak"].applyfunc(L.galois)).applyfunc(canon) == sp.zeros(2) for r in preserving),
    }
    # birth pair (upper at one end, lower at the other): total charge -e subspace span{UD, DU} of 2' x 2'
    ud, du = sp.Matrix([0, 1, 0, 0]), sp.Matrix([0, 0, 1, 0])
    fixed_charge["birth_pair_singlet_invariant_under_all_120_lifts"] = all(
        (sp.kronecker_product(r["weak"], r["weak"]) * (ud - du) - (ud - du)).applyfunc(canon) == sp.zeros(4, 1)
        for r in rows)
    # identity-map word with the nontrivial lift: code charge reader along the word
    state, along = down, []
    for p in zrow["word"]:
        state = (next(x for x in rows if x["word"] == (p,))["weak"] * state).applyfunc(E)
        along.append(str(canon(state[1] * sp.conjugate(state[1]))))
    assert (state + down).applyfunc(canon) == sp.zeros(2, 1)
    fixed_charge["identity_map_word"] = {"word": list(zrow["word"]),
                                         "charge_minus_e_probability_after_each_vertex_turn": along,
                                         "final_lower_amplitude": str(canon(state[1]))}

    # fixed-analyzer ratio for one and two turns of the vertex-2 word: weak lift (2') and planted type 2
    r2 = next(r for r in rows if r["word"] == (2,))
    up = sp.Matrix([1, 0])

    def upper_prob(m, k):
        amp = E((up.T * (m ** k) * down)[0])
        return canon(amp * sp.conjugate(amp))
    ratio_weak = canon(upper_prob(r2["weak"], 2) / upper_prob(r2["weak"], 1))
    planted2 = r2["weak"].applyfunc(L.galois)
    ratio_spatial = canon(upper_prob(planted2, 2) / upper_prob(planted2, 1))
    assert canon(ratio_weak - (3 - S5) / 2) == 0 and canon(ratio_spatial - (3 + S5) / 2) == 0
    record = json.loads((ROOT / WEAK_LIFT).read_text())
    assert canon(sp.sympify(record["weak_flip_ratio_2_to_1_exact"]) - ratio_weak) == 0
    assert canon(sp.sympify(record["spatial_spin_half_flip_ratio_2_to_1_exact"]) - ratio_spatial) == 0

    # control (a): a declared two-level record on which each lift acts by the Galois conjugate of the weak block
    planted = {r["word"] + r["map"]: r["weak"].applyfunc(L.galois) for r in rows}
    for r in rows:
        for p in (2, 6):
            gen = next(x for x in rows if x["word"] == (p,))
            prod_w = (gen["weak"] * r["weak"]).applyfunc(E)
            tgt = next(x for x in rows if (x["weak"] - prod_w).applyfunc(E) == sp.zeros(2))
            assert (planted[gen["word"] + gen["map"]] * planted[r["word"] + r["map"]]
                    - planted[tgt["word"] + tgt["map"]]).applyfunc(E) == sp.zeros(2)
    planted_char = lambda r: canon(planted[r["word"] + r["map"]].trace())
    corotates = True
    for r in rows:
        S = planted[r["word"] + r["map"]]
        for j in range(3):
            lhs = (S * L.PAULI[j] * S.H).applyfunc(E)
            rhs = sum((r["colour"][i, j] * L.PAULI[i] for i in range(3)), sp.zeros(2))
            corotates &= (lhs - rhs.applyfunc(E)).applyfunc(canon) == sp.zeros(2)
    locked = lambda r: canon(planted_char(r) * r["chi_weak"])
    control_a = {"census_decomposition": decompose(planted_char), "full_turn_sign": zsign(planted_char),
                 "bloch_vector_co_rotates_with_slow_band_on_all_120_lifts": corotates,
                 "fixed_analyzer_ratio_2_to_1": str(ratio_spatial),
                 "locked_to_weak_lift": {"decomposition": decompose(locked), "full_turn_sign": zsign(locked)}}

    # theorem side: z on C^2 x M15, M15 = Lambda^2 C^5 + Lambda^4 C^5 (gauge paper), and central signs on the levels
    rz = [1, 1, 1, -1, -1]
    m15 = [int(np.prod([rz[i] for i in s])) for k in (2, 4) for s in combinations(range(5), k)]
    locked_count = Counter(-1 * x for _ in range(2) for x in m15)
    assert locked_count[-1] == 14 and locked_count[1] == 16
    n_quanta, n2 = [0, 1, 1, 1, 1, 1, 2], [0, 0, 0, 0, 1, 1, 2]
    theorem_side = {
        "C2_x_M15_independent_spin_factor_minus_one_on": 2 * len(m15),
        "C2_x_M15_locked_diagonal": {"minus": locked_count[-1], "plus": locked_count[1]},
        "central_signs_on_seven_levels": {"minus_one_to_N": [(-1) ** k for k in n_quanta],
                                          "rho_z": [(-1) ** k for k in n2],
                                          "minus_one_to_3Q": [(-1) ** (q % 2) for q in CHARGE_THIRDS]}}

    result = {
        "release": RELEASE, "release_data_read": False, "seed": None,
        "inputs_sha256": {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in INPUTS},
        "group": "120 signed lifts of the atomic-rechart.json vertex-turn words, exact over Q(sqrt5, i)",
        "classes": class_rows,
        "census": table,
        "joint_spaces_weak_levels_with_a_record_turned_through_the_port_map": joint,
        "charge_minus_e_line": fixed_charge,
        "clock_pair_at_port_0": clock_pair,
        "fixed_analyzer_ratio_2_to_1": {
            "weak_lift": str(ratio_weak), "planted_type_2": str(ratio_spatial),
            "weak_lift_float": round(float(ratio_weak), 6), "planted_type_2_float": round(float(ratio_spatial), 6),
            "registered_record_weak_lift_json": {
                "ratio": record["fixed_analyzer_simulated_ratio"],
                "interval_joint_99": record["ratio_interval_joint_99"],
                "ratio_rounded": round(record["fixed_analyzer_simulated_ratio"], 4),
                "interval_joint_99_rounded": [round(x, 3) for x in record["ratio_interval_joint_99"]]}},
        "control_a_planted_doublet": control_a,
        "theorem_side": theorem_side,
    }
    (HERE / "census.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({k: result[k] for k in ("census", "joint_spaces_weak_levels_with_a_record_turned_through_the_port_map",
                                              "charge_minus_e_line", "fixed_analyzer_ratio_2_to_1",
                                              "control_a_planted_doublet")}, indent=1))


if __name__ == "__main__":
    main()
