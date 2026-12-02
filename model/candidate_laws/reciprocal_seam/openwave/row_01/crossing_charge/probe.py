"""Electrical readout during and after an actual v3 primary vacancy service."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import (
    LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write,
)
from tools.strict_json import load
from ...row_02.herald import require
from ...row_03.clock_draws import ordered_counts
from ..regional_moments import calibrated_turns

HERE = Path(__file__).resolve().parent
STAGED = HERE.parent.parent / "row_02" / "staged-motion.json"
TRIALS = 4096
SEED = 202612020142
WEAK = [WEAK_UP, WEAK_DOWN]


def parked_write(a, b):
    if abs(LOADS[a] - LOADS[b]) == 2:
        return charged_write(a, b)
    return {(coin, LOADS[a] - LOADS[b], a, b): sp.sqrt(2)/2 for coin in (0, 1)}


def exact_reduction(write, parked):
    """Compute W* (controlled peer turn) W on both input weak columns.

    The four letters are independent matrix elements of the peer's turn.
    Contract against every blank column, including inputs outside the weak code.
    """
    cols = {(a, b): write(a, b) for a, b in product(range(len(LOADS)), repeat=2)}
    used = set()
    for (a, b), column in cols.items():
        require(all(label[1] == LOADS[a] - LOADS[b] for label in column),
                "Coarse guard disagrees with input")
        require(used.isdisjoint(column) and sum(v*v for v in column.values()) == 1,
                "Write fails orthonormality")
        used.update(column)
    u = sp.Matrix(2, 2, sp.symbols("u:4"))
    clean = sp.eye(2) if parked else (sp.eye(2) + u)/2
    checked = 0
    for peer_index in (0, 1):
        for i, initial in enumerate(WEAK):
            inputs = (VACANT, initial) if peer_index == 0 else (initial, VACANT)
            staged = defaultdict(lambda: sp.S.Zero)
            for label, amplitude in cols[inputs].items():
                peer_code = label[2 + peer_index]
                if peer_code == VACANT:
                    staged[label] += amplitude
                    continue
                require(peer_code in WEAK, "Unrecognized peer stock")
                for j, target in enumerate(WEAK):
                    changed = list(label)
                    changed[2 + peer_index] = target
                    staged[tuple(changed)] += u[j, WEAK.index(peer_code)] * amplitude
            for basis, col in cols.items():
                expected = 0
                if basis[peer_index] == VACANT and basis[1 - peer_index] in WEAK:
                    expected = clean[WEAK.index(basis[1 - peer_index]), i]
                overlap = sum(amplitude.conjugate() * staged.get(k, 0) for k, amplitude in col.items())
                require(sp.simplify(overlap - expected) == 0, "Changed blank-return amplitude")
                checked += 1
    return checked


def squared_norm(vector):
    """Binary64 real and imaginary dot products with one rounding per multiply-add."""
    def squares(parts):
        total = 0.
        for component in parts:
            # Emulate fused multiply-add exactly, including on Python 3.12.
            total = float(Fraction(float(component))**2 + Fraction(total))
        return total
    return squares(vector.real) + squares(vector.imag)


def run(*, native_arithmetic=False):
    norm = (lambda v: np.vdot(v, v).real) if native_arithmetic else squared_norm
    draw = np.random.Generator.multinomial if native_arithmetic else ordered_counts
    # The staged receipt was obtained from authenticated native archives.
    earlier = json.loads(STAGED.read_text())
    require(earlier["sharp_input_candidate_then_receiver"] == [1, 0]
            and earlier["service_rank"] > earlier["formation_rank"]
            and earlier["early_herald_probability"] == {"upper": "1/2", "lower": "1/2"},
            "Selected vacancy crossing or partner preparation changed")
    sites = [earlier[k] for k in ("original_held_partner", "candidate", "vacant_receiver")]
    require(len(set(sites)) == 3 and sorted(sites[1:]) == sorted(earlier["native_operands_high_ballot_then_low"]),
            "Source and local boundary peer disagree")
    source_checks = {name: exact_reduction(write, parked)
                     for name, write, parked in [("native", charged_write, False),
                                                  ("parked_control", parked_write, True)]}
    turns, weights, q = calibrated_turns()
    require(q[WEAK_UP] == 0 and q[WEAK_DOWN] == -3, "Charge calibration changed")
    radius = sqrt(2 * np.dot(weights, weights) * log(2*6/0.01)/TRIALS)
    result = {"release": earlier["release"], "level": 202, "source_seed": earlier["seed"],
              "offset_base": earlier["native_address_offset_base"], "sites_herald_source_peer": sites,
              "earlier_staged_receipt_sha256": sha256(STAGED.read_bytes()).hexdigest(),
              "formation_and_service_rank": [earlier["formation_rank"], earlier["service_rank"]],
              "source_check_blank_matrix_entries_each_law": source_checks, "seed": SEED,
              "draws_per_joint_setting": TRIALS, "simultaneous_99pct_charge_halfwidth": radius,
              "joint_count_order": ["plus_clean", "plus_failed", "minus_clean", "minus_failed"],
              "conditions": []}
    for cut_id, cut in enumerate(("native_stage", "native_after_return", "parked_stage")):
        for code, name in ((0, "upper_neutral"), (1, "lower_charged")):
            s = np.eye(2)[:, code]
            rng = np.random.default_rng(np.random.SeedSequence([SEED, cut_id, code]))
            records, y_means, y_exact = [], [], []
            failures = observations = 0
            for k, u in enumerate(turns):
                clean = (s + u @ s)/2 if cut == "native_stage" else s
                failure = 1 - norm(clean)
                overlap = np.vdot(s, clean)
                # Only the arm with a turn can leave the original blank sector.
                require(abs(failure/2 - (1-overlap.real)/2) < 1e-12,
                        "X-minus law differs from unconditional recovery failure")
                entry = {"port": k//2, "turn_sign": (1, -1)[k%2]}
                for axis, factor in (("X", 1), ("Y", -1j)):
                    prob = []
                    for sign in (1, -1):
                        v = (s + sign * factor * clean)/2
                        prob.extend([norm(v), failure/4])
                    require(min(prob) > -1e-13 and abs(sum(prob)-1) < 1e-12,
                            "Incomplete pointer law")
                    counts = draw(rng, TRIALS, np.maximum(0, prob)).tolist()
                    entry[axis] = counts
                    failures += counts[1] + counts[3]
                    observations += TRIALS
                    if axis == "Y":
                        y_means.append((sum(counts[:2]) - sum(counts[2:]))/TRIALS)
                        y_exact.append(overlap.imag)
                records.append(entry)
            expect = -0.5 if cut == "native_stage" and code == 1 else 0.
            require(abs(np.dot(weights, y_exact) - expect) < 1e-12, "Electrical response differs")
            sampled = float(np.dot(weights, y_means))
            require(abs(sampled - expect) <= radius, "Sampled comparison outside registered interval")
            result["conditions"].append({"cut": cut, "source": name,
                                         "charge_exact": expect, "charge_observed": sampled,
                                         "failed_blank": failures, "total_pointers": observations,
                                         "pulse_counts": records})
    return result


def verify(archived, calculated):
    """Compare every count exactly and allow roundoff only in weighted summaries."""
    def checked_float(stored, computed):
        # 24 terms, each bounded by |weight| <= 1/3 and |pointer mean| <= 1.
        # 256 eps bounds even a sequential binary64 reduction at this scale.
        require(type(stored) is float and abs(stored - computed) <= 256*np.finfo(float).eps,
                "Derived charge summary differs")
        return stored

    compared = dict(calculated)
    compared["conditions"] = [
        dict(panel, charge_observed=checked_float(stored["charge_observed"], panel["charge_observed"]))
        for stored, panel in zip(archived["conditions"], calculated["conditions"], strict=True)]
    require(json.dumps(archived, sort_keys=True, allow_nan=False)
            == json.dumps(compared, sort_keys=True, allow_nan=False),
            "Crossing-charge receipt differs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--native-arithmetic", action="store_true",
                        help="Use this installation's original NumPy vdot and multinomial")
    args = parser.parse_args()
    data = run(native_arithmetic=args.native_arithmetic)
    if args.verify:
        archived = load(HERE / "results.json")
        if args.native_arithmetic:
            require(archived == data, "Original NumPy acquisition differs from the stored receipt")
        else:
            verify(archived, data)
        print("Verified all 288 signed charge histograms and their weighted summaries.")
    else:
        print(json.dumps(data, indent=2))
