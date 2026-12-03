"""Audit two named Level 202 preparations and the limits of their property meters."""
import argparse
import hashlib
from itertools import combinations
import json
from math import expm1, log, floor, ceil
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from model.experiments.joined_seam.replay import DOUBLE, VACANT
from ...common_port import strict_components
from .....coupled.spin_test.archive import CHART30, measured_chart
from .....particles.charge_shape_panel import PUBLIC, SHA

HERE = Path(__file__).resolve().parent
TWINS = (4391485517, 4293609368)
PAULI = (sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1))


def check(ok, message):
    if not ok:
        raise ValueError(message)


def colour_effect():
    # Opposite ports on axis i act by exp(i theta (I-P_i)) on colour.
    # Each such pair acts by a common scalar on the weak block. The
    # word comparing two axes cancels that scalar for every weak input.
    slow, fast = oriented_cell_frames()
    axes = [i for i in range(12) if not any(slow[:, i] == -slow[:, j] for j in range(i))]
    check(len(axes) == 6, "Unexpected native antipodal axes")
    for i in axes:
        check(any(slow[:, j] == -slow[:, i] and fast[:, j] == -fast[:, i] for j in range(12)),
              "Weak frame misses a colour antipode")
    projectors = [slow[:, i] * slow[:, i].T / slow[:, i].dot(slow[:, i]) for i in axes]
    total = sum(((a-b)**2 for a, b in combinations(projectors, 2)), sp.zeros(3))
    check(total.applyfunc(sp.simplify) == 8 * sp.eye(3), "Native antipodal colour frame differs")
    gain = sp.simplify((1-sp.cos(sp.pi/6))*8/30)
    # Inspect actual registered strict columns before taking a marginal.
    singlet = sp.Matrix([0, 1, -1, 0])/sp.sqrt(2)
    for inputs in ((DOUBLE, VACANT), (VACANT, DOUBLE)):
        vecs = strict_components(*inputs)
        rho = sum((v*v.H for v in vecs.values()), sp.zeros(4))
        check(rho == singlet*singlet.H, "A strict orientation changed the weak pair")
    return gain, axes


def spin_identifiability():
    # Reconstruct the registered idle chart's adjoint from its exact axis.
    n = ((sp.sqrt(5)-1)/4, sp.Rational(1, 2), (sp.sqrt(5)+1)/4)
    half_turn = sum((x*s for x, s in zip(n, PAULI, strict=True)), sp.zeros(2))
    lifts = (half_turn, -sp.I*half_turn)
    joint = []
    for lift in lifts:
        check((lift.H*lift).applyfunc(sp.simplify) == sp.eye(2), "Nonunitary comparison")
        signs = sp.Matrix(3, 3, lambda i, j: -sp.trace(PAULI[i]*lift*PAULI[j]*lift.H)/2)
        joint.append(signs.applyfunc(sp.simplify))
    check(joint[0] == joint[1], "Two same-path phase conventions gave different joint outcomes")
    published = measured_chart()[0, 0]
    check(np.allclose(np.array(joint[0], dtype=float), published[0], atol=2e-14, rtol=0)
          and np.allclose(published[1], -np.eye(3), atol=2e-14, rtol=0),
          "Exact half-turn model differs from registered outward or corrected idle measurements")
    # A coherent control on one path and an untouched reference path would
    # instead compare the squared word's phase. These are prospective readings.
    bright = []
    for sign, lift in zip((1, -1), lifts, strict=True):
        check((lift**2-sign*sp.eye(2)).applyfunc(sp.simplify) == sp.zeros(2),
              "Doubled half turn failed")
        bright.append((1+sign)//2)
    return {"chart": 30, "trial": 0, "outward_joint_pauli_products": 9,
            "same_path_max_exact_difference": 0,
            "squared_half_turn_relative_signs": [1, -1],
            "proposed_idle_vs_two_half_turn_interferometer_bright_probabilities": bright,
            "physical_whole_excitation_rotation_record": None}


def joined_pair(package, gain):
    assays = package["measurements"]
    charges = assays["charge_panel"]["bookings"]
    colours = assays["added_colour_panel"]["bookings"]
    routes = json.loads((HERE.parent/"inverse-transport.json").read_text())
    check(routes["source_panel_sha256"] == SHA, "Route audit belongs to a different release")
    indices = [{(r["board"], r["component_id"]): r for r in rows}
               for rows in (charges, colours, routes["sources"])]
    rows = []
    for component in TWINS:
        charge, colour, route = [by_key["l202", component] for by_key in indices]
        ids = [charge[n+"_offset"] for n in ("source", "partner", "receiver")]
        check(ids == route["source_partner_receiver_offsets"]
              and all(charge[n] == colour[n] for n in ("source", "partner", "receiver", "chart", "shape")),
              "The recorded charges, colour meters and receiver refer to different bookings")
        check(charge["shape"] == "single_seam_dipole" and charge["marked_seams"] == 1
              and charge["face_degrees_and_signed_sums"] == [[1, -1], [1, 1]]
              and charge["signed_seam_increment"] == -1
              and charge["source_seam_face_sums"] == route["source_face_sums"] == [-1, 1]
              and charge["receiver_face_sums"] == route["receiver_face_sums"],
              "The two-source signed dipole comparison changed")
        terminal = charge["archived_terminal"]
        check(charge["chart"] == 30 and route["archived_command_and_analyzers"] == [0, "Z", "Z"]
              and route["idle_matches_archived_setting"] and terminal["raw_joint"] == 2
              and terminal["incoming_byte"] == route["archived_receiver_copy"]
              and terminal["corrected_joint"] == route["archived_corrected_joint_word"],
              "Original setting or terminal registers disagree")
        branch = terminal["branch"]
        measured = charge["meter"][branch]
        finite = colour["branches"][branch]["finite_colour_loop"]
        trials = finite["accepted"]
        check(finite["dark_count"] == 0 and sum(n for n, _ in finite["per_word_accepted_and_dark"]) == trials,
              "Colour dark-port total or its 15 word counters changed")
        # Recompute the deposited two-sided exact zero-success bound. Family
        # includes 32 tagged cohorts and two controls, regardless of our subset.
        triplet_upper = -expm1(log(0.05/(2*34))/trials) / float(gain)
        check(abs(triplet_upper-finite["code_colour_occupation_upper_95"]) < 1e-11,
              "Derived triplet bound differs from the released calibration")
        lo, hi = measured["simultaneous_95"]
        rows.append({"board": "l202", "component": component, "source_partner_receiver": ids,
                     "source_face_sums": charge["source_seam_face_sums"],
                     "receiver_face_sums": charge["receiver_face_sums"],
                     "formation_rank": route["formation_rank"],
                     "archived_idle_ZZ_branch": branch,
                     "receiver_inbox": terminal["incoming_byte"],
                     "corrected_joint": terminal["corrected_joint"],
                     "replica_code_charge_simultaneous95": [floor(10000*lo)/10000, ceil(10000*hi)/10000],
                     "replica_colour_accepted": trials, "replica_colour_dark": 0,
                     "triplet_weight_simultaneous95_upper": ceil(1e7*triplet_upper)/1e7})
    check([r["archived_idle_ZZ_branch"] for r in rows] == ["lower", "upper"],
          "Witness failed to separate weak outcomes")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurement", type=Path, help="Offline copy of published property-measurements.json")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.measurement:
        raw = args.measurement.read_bytes()
    else:
        with urlopen(PUBLIC, timeout=45) as response:
            raw = response.read()
    check(hashlib.sha256(raw).hexdigest() == SHA, "Unexpected property panel")
    gain, axes = colour_effect()
    result = {"law": "Reciprocal Seam v3", "property_panel_sha256": SHA, "idle_chart_table_sha256": CHART30,
              "antipodal_axis_representatives": axes, "average_colour_dark_effect_gain": str(gain),
              "strict_write_weak_singlet_orientations_verified": 2,
              "bookings": joined_pair(json.loads(raw), gain), "spin_test": spin_identifiability()}
    if args.verify:
        check(result == json.loads((HERE/"result.json").read_text()), "Deposited result differs")
        print("Verified Level 202 signed dipole twins, colour effect and chart phase ambiguity.")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
