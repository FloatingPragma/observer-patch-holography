"""Decode two primary electric currents at an outside head, with and without a local relay."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json

import sympy as sp

from ....electric import repair_terms
from ...receipts import matches
from .native import HERE, RECEIPT, SURVEY, load_inputs

# Column-pivoted QR on the transpose of the ordinary six-template calibration
# selected these six rows per receiver. Certify their gain using rational arithmetic.
READ_SLOTS = (
    (3, 26, 28, 31, 34, 36),
    (0, 9, 27, 29, 34, 36),
    (0, 9, 26, 28, 33, 35),
    (3, 16, 26, 28, 34, 36),
    (3, 25, 27, 33, 35, 36),
)
OUTPUT = HERE / "source-decoding.json"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def source_calibration(archive):
    """Enumerate the two recorded birth outcomes with the OPH repair law."""
    groups = {"equal": Counter(), "opposite": Counter()}
    indices = [(archive["owners"].index(a), archive["owners"].index(b))
               for a, b in archive["primary_pairs"]]
    births = [i for i, edge in enumerate(archive["primary_pairs"]) if edge in archive["birth_pairs"]]
    require([archive["primary_pairs"][i] for i in births] == archive["birth_pairs"],
            "The primary booking must contain both births in receiver order")
    for word in archive["primary_openings"]:
        for fine in product(*[((0,), range(1, 6), (6,))[load] for load in word]):
            branches = [(fine, ())]
            for k, (a, b) in enumerate(indices):
                exits = []
                for stocks, records in branches:
                    terms = repair_terms(stocks[a], stocks[b])
                    for term in terms:
                        birth = term.collar is not None
                        require(birth == (k in births) and term.flux % 3 == 0 and
                                Q(term.amplitude)**2 == (Q(1, 4) if birth else 1),
                                "The sharp repair branches have different weights or birth labels")
                        next_stocks = list(stocks)
                        next_stocks[a], next_stocks[b] = term.left, term.right
                        pair = ((term.collar[1], term.flux // 3),) if birth else ()
                        exits.append((next_stocks, records + pair))
                branches = exits
            require(len(branches) == 16, "Each opening must have sixteen equally weighted outcomes")
            for _, ((sign_i, i), (sign_j, j)) in branches:
                groups["equal" if sign_i == sign_j else "opposite"][f"{i},{j}"] += 1
    return groups


def outside_readout(native, survey):
    archive = survey["archive"]
    installations = archive["installations"]
    require(
        native["release"] == survey["release"]
        and native["manifests"] == survey["manifests"]
        and native["ordinary_rows_sha256"] == archive["ordinary_rows_sha256"]
        and native["stations"] == [a for a, _, _ in installations]
        and native["head_edges"] == [e for _, _, e in installations],
        "Signed heads do not belong to these preparations and observers",
    )
    left, right = archive["birth_pairs"]

    def faces_on(bond):
        return [
            j for j, face in enumerate(archive["faces"])
            if any({a, b} == set(bond) for a, b in zip(face, face[1:] + face[:1], strict=True))
        ]

    require(faces_on(left) == [] and faces_on(right) == [0], "Source illumination changed")
    require(
        all(sorted(left) != e for e in native["head_edges"]),
        "An enrolled receiver directly sees the previously hidden primary current",
    )
    signed = native["signed"]
    backgrounds = native["backgrounds"]
    marks = native["held_marks"]
    require(len(marks) == 5 and marks[-1] == 0, "The relay needs its reserved launch channel")
    bins = {f"{i},{j}" for i in (-1, 0, 1) for j in (-1, 0, 1)}
    require(
        set(backgrounds) == set(native["broadcast_with_marks"]) == set(native["broadcast_backgrounds"]) == bins,
        "Missing source class",
    )
    groups = native["source_counts"]
    require(isinstance(groups, dict) and set(groups) == {"equal", "opposite"} and
            all(isinstance(row, dict) and set(row) <= bins and
                all(type(n) is int and n > 0 for n in row.values()) for row in groups.values()),
            "Source counts require occupied current bins with positive integer multiplicities")
    require(groups == source_calibration(archive), "Recorded within-collar counts differ from the repair law")
    total = sum(sum(c.values()) for c in groups.values())
    ordinary = Q(sum(groups["equal"].values()), total)
    require(ordinary == Q(6, 11) and total == 2112, "Wrong primary booking weights")

    def book(x):
        return {
            key: sum(weight * Q(c.get(key, 0), sum(c.values()))
                     for c, weight in ((groups["equal"], x), (groups["opposite"], 1 - x)))
            for key in sorted(bins)
        }

    weights = {"ordinary": book(ordinary), "held": book(Q(25, 44))}
    results = []
    summary = {}
    for k, station in enumerate(native["stations"]):
        def column(panel):
            return sp.Matrix([sp.Rational(row[k]) for row in panel])

        zero = column(backgrounds["0,0"])
        right_response = column(backgrounds["0,1"]) - zero
        design = right_response.row_join(sp.Matrix.hstack(*(column(panel) for panel in signed)))
        first_full = list(design.T.rref()[1])
        require(len(first_full) == 6, "Whole source/launch record has a further null direction")
        slots = list(READ_SLOTS[k])
        inverse = design[slots, :].inv()
        gain = max(sum(abs(e) for e in inverse.row(i)) for i in range(6))
        # Two independent raw tap readings form the background difference.
        epsilon = Q(1)
        while 4 * gain * epsilon >= 1:
            epsilon /= 2

        passive = {}
        relayed = {}
        for key in sorted(bins):
            i, j = map(int, key.split(","))
            plain = column(backgrounds[key]) - zero
            require(plain == right_response * j, "The raw passive head sees another source component")
            passive[key] = tuple(plain)
            for panel, nuisance in (
                (native["broadcast_backgrounds"], [0] * 5),
                (native["broadcast_with_marks"], marks),
            ):
                delta = column(panel[key]) - zero
                recovered = inverse * delta[slots, :]
                require(design * recovered == delta, "Held trace leaves the calibrated signal span")
                require(list(recovered) == [j, *nuisance[:4], i], "Wrong primary or auxiliary signal")
                relayed[key] = tuple(map(int, (recovered[-1], recovered[0])))
        passive_laws = {}
        held_cov = {}
        for arm, probabilities in weights.items():
            raw_law = Counter()
            remote = Counter()
            for key, weight in probabilities.items():
                raw_law[passive[key]] += weight
                remote[relayed[key]] += weight
            require(sum(remote.values()) == 1 and
                    all(remote[i, j] == probabilities[f"{i},{j}"]
                        for i, j in product((-1, 0, 1), repeat=2)),
                    "The reconstructed joint law differs from its calibrated source")
            passive_laws[arm] = raw_law
            mean_l = sum(x*p for (x, y), p in remote.items())
            mean_r = sum(y*p for (x, y), p in remote.items())
            held_cov[arm] = sum(x*y*p for (x, y), p in remote.items()) - mean_l * mean_r
        require(passive_laws["held"] == passive_laws["ordinary"], "Passive arms became distinguishable")
        require(held_cov == {"ordinary": Q(1, 44), "held": Q(3, 88)}, "Wrong remote covariance")
        summary = {k: str(v) for k, v in held_cov.items()}
        results.append({
            "station": station,
            "first_independent_appointments": first_full,
            "read_appointments": slots,
            "maximum_absolute_inverse_row_sum_rounded_up": int(sp.ceiling(gain)),
            "sufficient_absolute_error_per_raw_tap": str(epsilon),
            "distinct_passive_histories": len(set(passive.values())),
            "distinct_relayed_current_pairs": len(set(relayed.values())),
        })
    return {
        "source_owners": archive["owners"],
        "birth_pairs": [left, right],
        "active_faces_incident_on_birth_edges": [faces_on(left), faces_on(right)],
        "relay_face": archive["instrument_faces"][4],
        "relay_owner": left[1], "relay_reserve": left[0],
        "independent_marks_in_held_trial": marks,
        "within_collar_current_counts": groups,
        "reconstructed_joint_probabilities_by_current_pair": {
            arm: {key: str(p) for key, p in law.items()} for arm, law in weights.items()
        },
        "reconstructed_covariance_in_e_squared": summary,
        "held_minus_ordinary_covariance": str(Q(summary["held"]) - Q(summary["ordinary"])),
        "receivers": results,
    }


def run(native_path=RECEIPT, survey_path=SURVEY):
    native, survey, native_digest = load_inputs(native_path, survey_path)
    return {"native_sha256_lf": native_digest, "survey_sha256_lf": native["survey_sha256_lf"],
            **outside_readout(native, survey)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        OUTPUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    elif not matches(OUTPUT, result):
        raise ValueError("Remote source decoding differs from the deposited result")
    print("Five receivers recover the two relayed currents, including the zero outcomes.")


if __name__ == "__main__":
    main()
