"""Recover adjacent vacancy–excess coincidences from the terminal 15-port guide records."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import ceil, floor, log, sqrt
from pathlib import Path

from model.candidate_laws.interval_echo.openwave.row_11_spectrum.mobile_bound import (
    measure as source,
)

HERE = Path(__file__).resolve().parent
BANDS = Path(source.__file__).with_name("results.json")
RECEIPT = HERE / "guide_coincidences.json"
WAIT = 33554432


def adjacent_opposites(word):
    return sum(a * b == -1 for a, b in zip(word, word[1:] + word[:1]))


def spectator_control(n, dipoles):
    """Fix one vacancy by translation. Sample labelled, oriented, nonoverlapping dipoles uniformly."""
    placements = [(i, (i + step) % n) for i in range(1, n) for step in (-1, 1)]
    total = opposite = 0
    for pairs in product(placements, repeat=dipoles):
        ports = [0, *(i for pair in pairs for i in pair)]
        if len(set(ports)) != len(ports):
            continue
        signed = [0] * n
        signed[0] = -1
        for hole, excess in pairs:
            signed[hole], signed[excess] = -1, 1
        total += 1
        opposite += adjacent_opposites(signed)
    return Fraction(opposite, n * total), total


def probability_interval(hits, shots, tests):
    error = sqrt(log(2 * tests / 0.01) / (2 * shots))
    return max(0.0, hits / shots - error), min(1.0, hits / shots + error)


def outward(bounds):
    return [floor(bounds[0] * 10**9) / 10**9, ceil(bounds[1] * 10**9) / 10**9]


def measure():
    archive = json.loads(BANDS.read_bytes())
    preparations = archive["preparations"]
    n = len(preparations[0]["route"])
    assert all(p["route"] == preparations[0]["route"] for p in preparations)
    shots = archive["shots_per_setting"]
    total_tests = 2 * len(archive["cases"])
    cases = []
    for case in archive["cases"]:
        d = case["defects"]
        h, excess = (d + 1) // 2, (d - 1) // 2
        initial = next(
            p["initial_route"]
            for p in preparations
            if sum(v != 1 for v in p["initial_route"]) == d
        )
        assert initial.count(0) == h and initial.count(2) == excess
        peak = Fraction(2 * excess, n)
        assert adjacent_opposites([v - 1 for v in initial]) == n * peak
        (record,) = (
            r for r in case["localized_flight"]["records"] if r["time"] == WAIT
        )
        intact = sum(record["core_by_first_port"])
        admitted = shots - record["source_refused"]
        assert intact + record["other_loads"] == admitted
        # No configuration can contribute more than two opposite bonds per excess.
        # Unresolved noncore bookings may contribute anywhere between zero and this cap.
        good = probability_interval(intact, admitted, total_tests)
        acceptance = probability_interval(admitted, shots, total_tests)
        bound = (float(peak) * good[0], float(peak))
        mixed = Fraction(2 * h * excess, n * (n - 1))
        dipole, placements = spectator_control(n, excess)
        if excess:
            assert bound[0] > max(mixed, dipole)
        cases.append(
            {
                "contrast": case["kappa"],
                "exceptions": d,
                "original_starts": shots,
                "intact_by_first_port": record["core_by_first_port"],
                "other_admitted": record["other_loads"],
                "refusals": record["source_refused"],
                "one_random_port_0_1_2": [
                    str(Fraction(i, n)) for i in (h, n - d, excess)
                ],
                "admission_interval": outward(acceptance),
                "observed_opposite_rate_enclosure_given_admission": [
                    str(Fraction(intact, admitted) * peak),
                    str(peak),
                ],
                "opposite_rate_99_given_admission": outward(bound),
                "opposite_rate_99_per_start": outward(
                    (bound[0] * acceptance[0], bound[1] * acceptance[1])
                ),
                "permuted_words_given_admission": str(mixed),
                "independent_neighbour_dipoles_given_admission": str(dipole),
                "labelled_nonoverlapping_dipole_placements_at_fixed_vacancy": placements,
            }
        )
    return {
        "scope": "One uniformly chosen nearest-neighbour bond of the 15-port material guide after a fixed flight. Both alternative preparations match the admission rate, net load and full single-port distribution under a common random translation. The comparisons use every original start.",
        "intervals": "At least 99% simultaneous counting coverage over all cases for acceptance and intact fraction. The upper bound on opposite bonds holds for every word in the measured inventory.",
        "source_sha256": sha256(BANDS.read_bytes()).hexdigest(),
        "wait": WAIT,
        "ports": n,
        "cases": cases,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(RECEIPT.read_bytes()) == result
    print(
        "Native guide adjacent opposite-load intervals:",
        [r["opposite_rate_99_given_admission"] for r in result["cases"]],
    )


if __name__ == "__main__":
    main()
