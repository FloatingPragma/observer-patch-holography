"""Coherent reading of a dressed birth threshold and a two-copy interaction."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import sympy as sp

from ....electric import CHARGE_THIRDS, repair_terms, swap_term

HERE = Path(__file__).resolve().parent
SITE_LOAD = (0, 1, 1, 1, 1, 1, 2)
WEAK = (0, 0, 0, 0, 1, 1, 2)
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def site_energy(left, right):
    """Commissioned site work pointer in full gaps, referenced to its input."""
    return Fraction((SITE_LOAD[left]-1)**2 + (SITE_LOAD[right]-1)**2, 2)


def input_column():
    raw = json.loads((HERE / "native.json").read_bytes())
    birth = raw["birth"]
    manifest_path = HERE.parents[2] / "runs/level202-r7904/manifest.json"
    digest = sha256(manifest_path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    if digest != MANIFEST or raw["manifest_sha256"] != digest or birth["service_rank"] != 49:
        raise ValueError("Wrong level-202 birth or release")
    f = Fraction(birth["initial_flux_thirds"])
    terms = repair_terms(0, 6, f)
    if len(terms) != 4 or len(birth["branches"]) != 4:
        raise ValueError("Incomplete strict column")
    rows = []
    for term, branch in zip(terms, birth["branches"], strict=True):
        labels = (term.left, term.right)
        if (labels != (branch["left"], branch["right"]) or
                term.collar != (branch["coin"], branch["collar"]) or
                Fraction(term.amplitude) != Fraction(branch["amplitude_halves"], 2) or
                term.flux != Fraction(branch["flux_thirds"])):
            raise ValueError("Native signed material, electric or collar column differs")
        # c4 uses E^2/36 for sharp flux in thirds with the magnetic field parked.
        field_work = (term.flux**2-f**2)/36
        if field_work != Fraction(branch["field_work_c4"]):
            raise ValueError("Field energy account disagrees with the Collider")
        rows.append((Fraction(term.amplitude), site_energy(0, 6)-site_energy(*labels),
                     field_work, labels[0] == 5))
    if sum(a*a for a, *_ in rows) != 1:
        raise ValueError("Non-normalized birth")
    return raw, rows


def register_law(rows, copies):
    """Projective readings: site work delivered, field energy gained, count of left -e."""
    records = Counter()
    for arms in product(rows, repeat=copies):
        probability = Fraction(1)
        for amplitude, *_ in arms:
            probability *= amplitude**2
        key = tuple(sum(arm[i] for arm in arms) for i in (1, 2, 3))
        records[key] += probability
    return [[str(site), str(field), count, str(p)] for (site, field, count), p in sorted(records.items())]


def reunion(rows, copies, site_quarters, field_quarters, joint_quarters=0,
            record_timing=False):
    """Complete path/reunion records for the controlled joint adjoint.

    The site register phase is in quarter-turns per delivered site gap.
    The field phase is in quarter-turns per 1/204 c4 unit of field gain.
    A joint apparatus can optionally phase the outcome with two charges at left.
    """
    a = sp.Matrix([sp.Rational(x[0]) for x in rows])
    ready = sp.eye(len(rows)+1)[:, 0]
    written = sp.Matrix.vstack(sp.zeros(1, 1), a)
    direction = ready-written
    inverse = sp.eye(len(ready))-direction*direction.T
    init, made = ready, written
    if copies == 2:
        init, made = sp.kronecker_product(init, init), sp.kronecker_product(made, made)
        inverse = sp.kronecker_product(inverse, inverse)
    elif copies != 1:
        raise ValueError("This reader uses one or two replicas")
    phased = sp.zeros(len(made), 1)
    # One blank followed by the four strict endpoints in each material register.
    addressed = list(product(range(len(rows)+1), repeat=copies))
    for i, ids in enumerate(addressed):
        if 0 in ids:
            continue
        words = [rows[j-1] for j in ids]
        exponent = sum(site_quarters*x[1] + field_quarters*204*x[2] for x in words)
        if copies == 2 and all(x[3] for x in words):
            exponent += joint_quarters
        if exponent.denominator != 1:
            raise ValueError("Meter settings do not give integral quarter-turns")
        phased[i] = made[i]*sp.I**int(exponent)
    early = inverse*phased
    overlap = (init.H*early)[0]
    # The late arm writes after phase exposure and uncomputes to ready.
    # When timing is copied, trace over orthogonal early and late records.
    records = {}
    for label, phase in (("x", 1), ("y", -sp.I)):
        bank = {}
        for port, sign in (("plus", 1), ("minus", -1)):
            blank = unreturned = 0
            for i, ids in enumerate(addressed):
                intensity = (abs(early[i])**2 + abs(init[i])**2
                             + (0 if record_timing else 2*sign*sp.re(phase*early[i]*init[i])))/4
                if all(j == 0 for j in ids):
                    blank += intensity
                else:
                    unreturned += intensity
            bank[port] = [str(blank), str(unreturned)]
        if sum(sp.Rational(v) for pair in bank.values() for v in pair) != 1:
            raise ValueError("Incomplete path and adjoint outcomes")
        records[label] = bank
    material = [str(sp.re(overlap)), str(sp.im(overlap))]
    return {"material_overlap_before_timing_trace": material,
            "observed_path_coherence": ["0", "0"] if record_timing else material,
            "path_ports_blank_or_nonblank": records}


def inventory_check():
    counts = Counter()
    for a, b in product(range(7), repeat=2):
        for menu, terms in (("repair", repair_terms(a, b)), ("exchange", (swap_term(a, b),))):
            for term in terms:
                if (WEAK[a]+WEAK[b] != WEAK[term.left]+WEAK[term.right]
                        or CHARGE_THIRDS[a]+CHARGE_THIRDS[b]
                        != CHARGE_THIRDS[term.left]+CHARGE_THIRDS[term.right]):
                    raise ValueError("A registered comparison changes total inventory")
                counts[menu] += 1
    return dict(counts)


def allocation():
    # Columns: energy above vacancy of double, lower and upper; contact correction
    # in the written pair; additional correction conditional on both left tags.
    single = sp.Matrix([[1, -1, -1, -1, 0]])
    both = sp.Matrix([[2, -2, -2, -2, -1]])
    matrix = single.col_join(both)
    # If two sources are strictly additive then the last entry of the energy
    # vector vanishes by that hypothesis. This is separate from knowing its value.
    unit_columns = sp.eye(5)
    recovered = [j for j in range(5) if matrix.col_join(unit_columns[j, :]).rank() == matrix.rank()]
    if recovered != [4]:
        raise ValueError("Wrong row space for the conditional two-copy weights")
    reference = sp.Matrix([[1, 0, -1, -1, 0]])
    if reference-single != unit_columns[1, :]:
        raise ValueError("Independent residual reference does not isolate the lower")
    # Examples in site gaps. All give single work 1 and conditioned double work 2.
    examples = [[3, 1, 1, 0, 0], [5, 2, 2, 0, 0], [3, 2, 1, -1, 0]]
    for v in examples:
        if list(matrix*sp.Matrix(v)) != [1, 2]:
            raise ValueError("Energy assignments disagree on the registered reports")
    return {
        "energy_columns": ["double", "charged_lower", "neutral_upper", "birth_interaction", "joint_interaction"],
        "material_work_rows": [[int(x) for x in matrix.row(i)] for i in range(matrix.rows)],
        "row_rank": matrix.rank(),
        "one_and_two_copy_site_work": [1, 2],
        "separately_identifiable_columns": recovered,
        "compatible_energy_assignments": examples,
        "sufficient_independent_reference_work_row": [int(x) for x in reference],
        "charged_lower_if_reference_measured": "reference_minus_single_work",
        "weak_sector_offset_examples_at_N_0_1_2_4": {
            "additive_N": [0, 1, 2, 4], "pair_only_N_choose_2": [0, 0, 1, 6],
        },
    }


def conditional_phase(two_copy_ports):
    """Invert the field-half-turn experiment with an independent late-path reference."""
    marginals = []
    for axis in ("x", "y"):
        blank, nonblank = two_copy_ports["path_ports_blank_or_nonblank"][axis]["plus"]
        marginals.append(sp.Rational(blank)+sp.Rational(nonblank))
    return [str(8*marginals[0]-3), str(8*marginals[1]-4)]


def report():
    native, rows = input_column()
    settings = {
        "zero": (0, 0, 0, False),
        "site_quarter": (1, 0, 0, False),
        "field_quarter": (0, 1, 0, False),
        "field_half": (0, 2, 0, False),
        "timing_copied": (0, 0, 0, True),
    }
    singles = {name: reunion(rows, 1, *s) for name, s in settings.items()}
    doubles = {name: reunion(rows, 2, *s) for name, s in settings.items()}
    doubles["conditional_half_turn"] = reunion(rows, 2, 0, 2, 2)
    doubles["conditional_quarter_turn"] = reunion(rows, 2, 0, 2, 1)
    return {
        "release": native["release"], "run": native["run"],
        "manifest_sha256": native["manifest_sha256"], "wiring_sha256": native["wiring_sha256"],
        "dressing_sha256": native["dressing_sha256"], "wasm_sha256": native["wasm_sha256"],
        "birth_owners": native["birth"]["owners"], "service_rank": native["birth"]["service_rank"],
        "native_inventory_comparisons": inventory_check(),
        "sharp_records_site_field_left_lowers_probability": {
            "one": register_law(rows, 1), "two_independent_replicas": register_law(rows, 2)},
        "settings_site_field_both_quarter_turns_timing_copied": {k: list(v) for k, v in settings.items()},
        "single_reunion": singles, "two_copy_reunion": doubles,
        "joint_phase_factor_recovered_real_imag": {
            k: conditional_phase(doubles[k]) for k in ("field_half", "conditional_half_turn",
                                                       "conditional_quarter_turn")},
        "allocation": allocation(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "threshold.json"
    record = report()
    if args.write:
        path.write_text(json.dumps(record, indent=2)+"\n", encoding="utf-8", newline="\n")
    elif record != json.loads(path.read_bytes()):
        raise SystemExit("Threshold receipt differs")
    else:
        print("Verified the one- and two-copy ledgers, all return ports and offset witnesses.")
