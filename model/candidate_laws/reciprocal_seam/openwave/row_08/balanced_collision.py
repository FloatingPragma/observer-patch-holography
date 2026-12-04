"""Collide opposite weak-stock charges on one current-resolved balanced guide."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
import sympy as sp

from model.experiments.joined_seam.replay import CELL_SEAMS

from ...electric import CHARGE_THIRDS, swap_term
from ..receipts import matches


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "balanced-collision.json"
SEED = 2026120408
ISSUED = 2**28
COUNTER_GRID = 2**32
WORDS = tuple(w for w in range(256) if w.bit_count() == 4)
SEED_WORD = 0b00001111
IDENTITY = np.eye(len(WORDS), dtype=int)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def guide():
    law = HERE.parents[1]
    prior = json.loads((law / "particles/standard_model/balanced-conjugates.json").read_bytes())
    custody = HERE.parent / "row_12/winding-colour-custody.json"
    raw = custody.read_bytes().replace(b"\r\n", b"\n")
    release = json.loads(raw)
    home = next(row for row in release["cases"] if row["home"] == 48006002)
    peer = next(row for row in home["neighbours"] if row["owner"] == 48006719)
    ports = [p for _, p in prior["eight_port_path"]]
    require(peer["tests"]["mutually_enrolled"] and ports[3:5] == [peer["home_mouth"], peer["peer_mouth"]],
            "The historical path uses another gateway")
    for start in (0, 4):
        local = ports[start:start + 4]
        require(len(set(local)) == 4 and all(tuple(sorted(pair)) in CELL_SEAMS for pair in zip(local, local[1:])),
                "Unregistered internal path")
    return {
        "release": release["release"],
        "run": release["run"],
        "native_manifest_sha256": release["native_manifest_sha256"],
        "custody_receipt_lf_sha256": sha256(raw).hexdigest(),
        "shot_for_enrollment": release["original_shot"],
        "path": [[home["home"] if i < 4 else peer["owner"], port] for i, port in enumerate(ports)],
        "historical_design_path": prior["eight_port_path"],
        "native_key_offsets": [home["home_key_offset"], peer["key_offset"]],
    }


def label(word, site):
    return 4 + ((word >> site) & 1)


def field(word):
    """Cumulative outward charge changes from the sharp reference word on the left of each seam."""
    change = 0
    pointers = []
    for site in range(7):
        change += CHARGE_THIRDS[label(word, site)] - CHARGE_THIRDS[label(SEED_WORD, site)]
        pointers.append(change)
    return tuple(pointers)


def exchange(a, b):
    """Permutation of the two guide stocks in all enrolled four-lower words."""
    bits = (1 << a) | (1 << b)
    return np.array([WORDS.index(w ^ (bits if label(w, a) != label(w, b) else 0)) for w in WORDS])


def swaps_and_calibration():
    adjacent = [exchange(i, i + 1) for i in range(7)]
    require(len({field(w) for w in WORDS}) == len(WORDS), "Pointer signatures do not distinguish words")
    for i, perm in enumerate(adjacent):
        for j, word in enumerate(WORDS):
            pointers = list(field(word))
            term = swap_term(label(word, i), label(word, i + 1), pointers[i])
            pointers[i] = term.flux
            after = WORDS[perm[j]]
            require((term.left, term.right, term.amplitude, term.collar, tuple(pointers)) ==
                    (label(after, i), label(after, i + 1), 1, None, field(after)),
                    "Native signed exchange disagrees with the path representation")
    # Conjugating one adjacent swap by its approach route restores the spectators.
    # This compiles both the source exchange and a controlled arbitrary-pair parity read.
    bonds = {}
    for a, b in combinations(range(8), 2):
        routed = np.arange(len(WORDS))
        for site in (*range(a, b), *range(b - 2, a - 1, -1)):
            routed = adjacent[site][routed]
        require(np.array_equal(routed, exchange(a, b)), "Routed pair read misses its slots")
        bonds[a, b] = IDENTITY - IDENTITY[routed]  # twice the dressed odd projector
    return bonds


def source(bonds, reverse):
    """Herald compatible endpoint stocks, exchange one across the guide, then read both odd."""
    left, right = (5, 4) if reverse else (4, 5)
    selected = np.array([all(label(w, i) == left for i in (0, 1)) and
                         all(label(w, i) == right for i in (6, 7)) for w in WORDS], dtype=int)
    after = selected[exchange(0, 7)]
    once = bonds[0, 1] @ after
    both = bonds[6, 7] @ once
    weights = [int(x @ x) for x in (selected, after, once, both)]
    require(weights == [6, 6, 12, 24], "Reference or selector multiplicities changed")
    changes = []
    for sites in (range(4), range(4, 8)):
        charges = np.array([sum(CHARGE_THIRDS[label(w, i)] for i in sites) for w in WORDS])
        charges = charges // 3
        changes.append(Fraction(int(charges @ (both**2)), weights[-1]) -
                       Fraction(int(charges @ (selected**2)), weights[0]))
    require(changes == ([-1, 1] if not reverse else [1, -1]), "Nominal sign and regional read disagree")
    return both, list(map(int, changes))


def exact_readings(bonds, active):
    twice_h = sum(bonds[i, i + 1] for i in range(7))
    parked = twice_h - bonds[3, 4]
    central = sum(bonds.values())
    left = sum(bonds[a, b] for a, b in combinations(range(4), 2))
    right = sum(bonds[a, b] for a, b in combinations(range(4, 8), 2))
    both_left = bonds[0, 1] @ bonds[2, 3]  # four times the joint projector
    uniform = np.ones(len(WORDS), dtype=int)
    require(np.all(central @ active == 14 * active) and np.all(central @ uniform == 0),
            "Mismatch of total odd-pair readings")
    for odd_twice in bonds.values():
        require(np.array_equal(central @ odd_twice, odd_twice @ central),
                "A permitted exchange changes the all-pair sum")
    require(active @ uniform == 0 and np.all(twice_h @ uniform == 0), "Reference-return test failed")
    require(np.array_equal(left @ parked, parked @ left) and np.all(left @ active == 4 * active) and
            np.all(left @ both_left == 6 * both_left), "Held gateway permits both signals on the left")
    require(np.array_equal(central @ both_left, (14 * IDENTITY + right) @ both_left),
            "A two-odd receiver failed to leave a symmetric opposite station")
    # Two local odd pairs at the left leave exactly two lowers at the right;
    # every permutation of the right-hand four sites fixes its symmetric state.
    target = np.array([((label(w, 0) - label(w, 1)) * (label(w, 2) - label(w, 3))) for w in WORDS])
    require(target @ target == active @ active and np.all(both_left @ target == 4 * target),
            "The receiver has another normalization")
    moments = []
    path = active.copy()
    for _ in range(4):
        moments.append(str(Fraction(int(target @ path), int(active @ active))))
        path = twice_h @ path
    require(moments[:3] == ["0"] * 3 and abs(Fraction(moments[3])) == Fraction(1, 2),
            "The first nonzero receiver amplitude shifted")
    return twice_h, parked, {
        "source_energy_mean_exchange_units": str(Fraction(int(active @ twice_h @ active), 2 * int(active @ active))),
        "random_pair_odd_at_any_exposure": "1/4",
        "joint_reference_return_at_any_exposure": 0,
        "bare_reference_probability_after_discarding_pointers": "1/70",
        "single_station_double_odd_with_gateway_held": 0,
        "single_station_amplitude_moments_in_twice_H": moments,
        "leading_single_station_probability_coefficient_at_exposure_power_6": "1/9216",
    }


def parity_probabilities(state, bonds):
    """Terminal Born probabilities for four commuting parity readers in path order."""
    branches = [state]
    for i in (0, 2, 4, 6):
        odd = [bonds[i, i + 1] @ v / 2 for v in branches]
        branches = [v - o for v, o in zip(branches, odd)] + odd
    return np.array([np.vdot(v, v).real for v in branches])


def energy_support(twice_h, active):
    """Isolate every populated line from the exact integer Krylov relation."""
    integer_h = twice_h.astype(object)
    powers = [active.astype(object)]
    for _ in range(12):
        powers.append(integer_h @ powers[-1])
    relations = sp.Matrix(np.column_stack(powers)).nullspace()
    require(len(relations) == 1 and relations[0][-1] == 1, "The twelve-line source certificate failed")
    coeffs = list(relations[0])
    polynomial = sp.Poly.from_list(list(reversed(coeffs)), sp.Symbol("twice_E"))
    intervals = polynomial.intervals(eps=sp.Rational(1, 10**8))
    require(len(intervals) == 12 and all(a > 0 and m == 1 for (a, _), m in intervals),
            "The populated spectrum contains a repeated, missing or nonpositive line")
    # Round the certified endpoints outwards to keep the printed bounds portable.
    scale = 10**7
    bounds = [[int(sp.floor(a * scale / 2)), int(sp.ceiling(b * scale / 2))] for (a, b), _ in intervals]
    return {
        "minimal_polynomial_in_twice_energy_ascending": list(map(int, coeffs)),
        "line_intervals_in_units_of_one_over_ten_million": bounds,
    }


def contact_comparison(twice_h, active, reads):
    """Compare the joint tag record with independent hard-core flights on the same path."""
    pairs = list(combinations(range(8), 2))
    incidence = np.array([[int(label(w, a) == label(w, b) == 5) for a, b in pairs] for w in WORDS])
    twice_pair = np.zeros((len(pairs), len(pairs)), dtype=int)
    one = np.zeros((8, 8), dtype=int)
    for i in range(7):
        one[i:i + 2, i:i + 2] += [[1, -1], [-1, 1]]
        for j, pair in enumerate(pairs):
            if (i in pair) != (i + 1 in pair):
                moved = tuple(sorted(set(pair) ^ {i, i + 1}))
                twice_pair[j, j] += 1
                twice_pair[j, pairs.index(moved)] -= 1
    require(np.array_equal(twice_h @ incidence, incidence @ twice_pair), "Two-orbital embedding failed")
    # Independent antisymmetric orbitals have the sum of the two one-orbital
    # diagonals. The native odd projector contributes zero on two adjacent lowers.
    contact = np.array([b == a + 1 for a, b in pairs], dtype=int)
    independent = twice_pair + 2 * np.diag(contact)
    require(all(independent[j, j] == one[a, a] + one[b, b] for j, (a, b) in enumerate(pairs)),
            "The contact correction missed a single-orbital energy")
    def tags(a, b):
        return np.array([int((a[0] in p) - (a[1] in p)) * int((b[0] in p) - (b[1] in p)) for p in pairs])

    start = tags((0, 1), (6, 7))
    target = tags((0, 1), (2, 3))
    mapped = incidence @ target
    require(np.array_equal(incidence @ start, active) and np.array_equal(incidence.T @ mapped, 6 * target),
            "Constituent orbitals use another joint source or receiver")
    matched = []
    for name, matrix in (("native", twice_pair), ("independent", independent)):
        e, u = eigh(matrix / 2)
        amplitude_weights = (target @ u) * (u.T @ start) / 4
        powers = start.copy()
        moments = []
        for _ in range(6):
            moments.append(str(Fraction(int(target @ powers), 4)))
            powers = matrix @ powers
        probabilities = {}
        for row in reads:
            if row["gateway"] == "open" and row["exposure"]:
                p = float(abs(amplitude_weights @ np.exp(-1j * e * row["exposure"]))**2)
                probabilities[str(row["exposure"])] = round(p, 10)
                if name == "native":
                    require(abs(p - row["probability_both_pairs_odd_at_left"]) < 1e-10,
                            "Independent two-orbital reduction lost the detector read")
        matched.append({"model": name, "amplitude_moments_in_twice_H": moments,
                        "single_station_double_odd_probabilities": probabilities})
    return matched


def sampling_probabilities(outcomes):
    """Digitize cumulative probabilities for a reproducible finite counter."""
    cumulative = np.cumsum(outcomes) / outcomes.sum()
    boundaries = np.rint(cumulative * COUNTER_GRID).astype(np.int64)
    boundaries[-1] = COUNTER_GRID
    counts = np.diff(boundaries, prepend=0)
    require(np.all(counts >= 0) and sum(counts) == COUNTER_GRID, "Invalid counter probability bins")
    return counts / COUNTER_GRID


def acquisitions(bonds, active, twice_h, parked):
    rng = np.random.default_rng(SEED)
    reads = []
    for clock_name, matrix in (("open", twice_h), ("gateway_held", parked)):
        values, modes = eigh(matrix / 2)
        initial = modes.T @ active / np.linalg.norm(active)
        for t in (0, 4, 16):
            state = modes @ (np.exp(-1j * t * values) * initial)
            outcomes = parity_probabilities(state, bonds)
            require(abs(outcomes.sum() - 1) < 1e-12, "Terminal parity probabilities lost weight")
            # Failed preparations terminate at the recorded stage. The first
            # herald uses the 70 routings of four lowers from the sharp seed.
            refs = int(rng.binomial(ISSUED, 1 / 70))
            selected = int(rng.binomial(refs, 3 / 35))
            first = int(rng.binomial(selected, 1 / 2))
            accepted = int(rng.binomial(first, 1 / 2))
            clicks = rng.multinomial(accepted, sampling_probabilities(outcomes))
            both_left = sum(outcomes[j] for j in range(16) if j & 3 == 3)
            both_right = sum(outcomes[j] for j in range(16) if j & 12 == 12)
            require(abs(both_left - both_right) < 1e-12, "Mirror stations disagree")
            require(outcomes[15] < 1e-24, "Both stations reported two odd pairs on one copy")
            if clock_name == "gateway_held":
                require(both_left < 1e-24, "Parked receiver gained a joint odd signal")
            reads.append({
                "gateway": clock_name, "exposure": t,
                "issued": ISSUED,
                "rejections_reference_endpoints_first_odd_second_odd": [
                    ISSUED - refs, refs - selected, selected - first, first - accepted],
                "accepted": accepted,
                "counts_by_odd_pair_mask": clicks.tolist(),
                "probability_both_original_pairs_even": round(sum(float(outcomes[j]) for j in (0, 2, 4, 6)), 10),
                "probability_both_pairs_odd_at_left": round(float(both_left), 10),
                "probability_two_odd_pairs_at_either_station": round(float(both_left + both_right), 10),
            })
    return reads


def report():
    chart = guide()
    bonds = swaps_and_calibration()
    active, charges = source(bonds, False)
    reversed_active, reversed_charges = source(bonds, True)
    require(np.array_equal(active, reversed_active), "The two conjugate preparations remained distinguishable")
    twice_h, parked, exact = exact_readings(bonds, active)
    reads = acquisitions(bonds, active, twice_h, parked)
    return {
        "guide": chart,
        "reference_placements": len(WORDS),
        "field_and_matter_columns_checked": 7 * len(WORDS),
        "reference_herald_from_sharp_seed": "1/70",
        "endpoint_herald_given_reference": "3/35",
        "joint_odd_herald_given_endpoint_herald": "1/4",
        "complete_source_probability_per_issued": "3/9800",
        "charge_changes_from_matched_preselection": [charges, reversed_charges],
        "exact": exact,
        "material_spectrum_on_the_open_source": energy_support(twice_h, active),
        "simulation_seed": SEED,
        "counter_cdf_denominator": COUNTER_GRID,
        "reads": reads,
        "collision_comparison": contact_comparison(twice_h, active, reads),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = report()
    if args.verify:
        require(matches(RECEIPT, result), "Different balanced-collision observations")
        print("Verified the signed source, both receiver coincidences and the stationary-reference test.")
    else:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
