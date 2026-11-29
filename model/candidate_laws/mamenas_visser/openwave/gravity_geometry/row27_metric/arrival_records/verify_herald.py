"""Recover the heralded arrival and its error budget from the two observers' words."""

import argparse
from bisect import bisect_right
import csv
from fractions import Fraction
import json
import math
from pathlib import Path
import struct
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from verify import CENSOR, confidence, digest, geometry, need  # noqa: E402


def conditional(t, wrong_survival):
    weights = [
        Fraction(4, 9) + t,
        Fraction(2, 9) - t,
        Fraction(2, 9) - t,
        Fraction(1, 9) + t,
    ]
    both_positive = [wrong_survival, wrong_survival**2, 1, wrong_survival]
    joints = [p * q for p, q in zip(weights, both_positive)]
    total = sum(joints)
    return total, [j / total for j in joints]


def causal_floor(spec, readers, d):
    """Allow transmission at every comparison, a superset of native causal influence."""
    sender = spec["remote"] if d else spec["home"]
    flagged = {12 * sender}
    ticks = 0
    _, steps = readers[d]
    for sweep in range(spec["horizon"]):
        for _, a, b, increment, internal in steps[sweep % 2]:
            ticks += increment
            if a in flagged or b in flagged:
                if internal >= 0:
                    return ticks
                flagged.update((a, b))
    raise ValueError("No admitted sequence to receiver")


def examine(report_file=HERE / "herald-records.zip", curves=None):
    with ZipFile(HERE / "records.zip") as z:
        directory = json.loads(z.read("protocol.json"))
    _, readers = geometry(directory)
    total_law, posteriors = {}, {}
    for collar, t in ((8, Fraction(-1, 24)), (9, Fraction(1, 24))):
        total_law[collar], posteriors[collar] = conditional(t, Fraction(1, 2**20))
    tv = sum(abs(low - high) for low, high in zip(posteriors[8], posteriors[9])) / 2
    floor = [causal_floor(directory, readers, d) for d in (0, 1)]
    report = {
        "theoretical_acceptance": {k: float(v) for k, v in total_law.items()},
        "wrong_source_given_acceptance": {
            k: float(1 - p[2]) for k, p in posteriors.items()
        },
        "maximum_event_difference_heralded_low_high": float(tv),
        "exact_total_variation_of_conditional_label_distributions": str(tv),
        "earliest_topologically_possible_receiver_booking": floor,
        "conditional_cdfs": "DKW across eight held first-mark distributions, family error 0.005. Chernoff binomial enrollment and primary intervals use an additional total 0.005.",
        "arms": {},
        "arrival_windows": {},
    }
    cdfs = {}
    counts = 0
    with ZipFile(report_file) as z:
        spec = json.loads(z.read("protocol.json"))
        need(
            spec["design_sha256"] == digest((HERE / "HERALD.md").read_bytes()),
            "herald protocol",
        )
        need(spec["board_sha256"] == directory["board_sha256"], "competing chambers")
        need(len(spec["jobs"]) == 8, "missing enrollment arms")
        p = spec["native_middle_reference_probabilities"]
        need(
            max(abs(x - y) for x, y in zip(p, (0.5, 0, 0.5))) <= 2e-13,
            "native orthogonality",
        )
        report["native_reference_mismatch_after_rounding"] = max(
            abs(x - y) for x, y in zip(p, (0.5, 0, 0.5))
        )
        collar = directory["collar_ports"][0] // 12
        need(
            all(
                any(
                    {a, b} == {12 * collar + i, 12 * collar + j}
                    for a, b in directory["edges"]
                )
                for i, j in spec["reference_edges"]
            ),
            "herald references are not adjacent chamber ports",
        )
        for name, job in spec["jobs"].items():
            n, d, c = job["count"], job["direction"], job["collar"]
            clock = readers[d][0]
            rows = list(struct.iter_unpack("<6H", z.read(name)))
            need(len(rows) == n == 8192, "lost preparations")
            times = []
            polar = [[], []]
            failures = [0] * 40
            true_wrong = 0
            counts += n
            for gate, source, t, u, pa, pb in rows:
                need(gate <= 40 and source in range(4), "herald word or source label")
                if gate != 40:
                    failures[gate] += 1
                    need(
                        t == CENSOR and (u, pa, pb) == (97, 97, 97),
                        "rejected arm was subsequently used",
                    )
                    need(source != 2, "middle lines should give no active herald")
                    continue
                true_wrong += int(source != 2)
                need(1 <= t <= 96 * clock or t == CENSOR, "bad receiver tick")
                need(
                    u == (1 + (t - 1) // clock if t < CENSOR else 97),
                    "coarse and fine clocks disagree",
                )
                if t < CENSOR and source == 2:
                    need(
                        t >= floor[d] and job["release"] == 1,
                        "unprovoked mark on a middle pair",
                    )
                times.append(t)
                polar[0].append(pa)
                polar[1].append(pb)
            times.sort()
            kept = len(times)
            need(kept + sum(failures) == n and kept > 0, "lost rejected records")
            ac = confidence(kept, n, 16)
            need(
                ac[0] <= float(total_law[c]) <= ac[1],
                "native source selection missed its reference law",
            )
            hits = bisect_right(times, 64 * clock)
            primary = confidence(hits, kept, 16)
            at = {t: bisect_right(times, t) / kept for t in range(96 * clock + 1)}
            eps = math.sqrt(math.log(16 / 0.005) / (2 * kept))
            cdfs[name] = at, eps
            if curves:
                for t, prob in at.items():
                    curves.writerow(
                        (name, t, prob, max(0, prob - eps), min(1, prob + eps))
                    )
            report["arms"][name] = {
                "attempted": n,
                "accepted": kept,
                "failed_word_counts_by_negative_index": failures,
                "accepted_wrong_line_pairs_in_audit": true_wrong,
                "enrollment_joint_99": ac,
                "local_first_mark_by_sweep64": hits,
                "probability": hits / kept,
                "joint_99": primary,
                "polar_a_b_hits_by_sweep64": [sum(t <= 64 for t in p) for p in polar],
                "upper_probability_of_mistag_given_accepted_and_hit": min(
                    1, float(1 - posteriors[c][2]) / primary[0]
                )
                if primary[0] > 0
                else None,
            }
        for d in (0, 1):
            for c in (8, 9):
                y, n = (f"d{d}-c{c}-r{i}" for i in (1, 0))
                ycdf, ye = cdfs[y]
                ncdf, ne = cdfs[n]
                upper = next((t for t in ycdf if ycdf[t] - ncdf[t] > ye + ne), None)
                need(
                    upper is not None and upper >= floor[d],
                    "no identifiable retarded response",
                )
                yes, no = report["arms"][y], report["arms"][n]
                need(
                    yes["joint_99"][0] > no["joint_99"][1],
                    "private bit cannot be locally decoded",
                )
                report["arrival_windows"][f"d{d}-c{c}"] = {
                    "geometric_causal_earliest_lower": floor[d],
                    "first_simultaneously_resolved_receiver_booking_upper": upper,
                    "balanced_bit_accuracy_using_only_receiver_mark_at_sweep64": 0.5
                    * (1 + yes["probability"] - no["probability"]),
                    "joint_99": [
                        0.5 * (1 + yes["joint_99"][0] - no["joint_99"][1]),
                        0.5 * (1 + yes["joint_99"][1] - no["joint_99"][0]),
                    ],
                }
    report.update(
        histories=counts,
        accepted=sum(x["accepted"] for x in report["arms"].values()),
        sha256=digest(report_file.read_bytes()),
        design_sha256=spec["design_sha256"],
    )
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument(
        "--curves",
        action="store_true",
        help="emit every receiver-appointment CDF as CSV",
    )
    args = parser.parse_args()
    writer = csv.writer(sys.stdout) if args.curves else None
    if writer:
        writer.writerow(
            (
                "arm",
                "receiver_booking",
                "conditional_probability",
                "joint_low",
                "joint_high",
            )
        )
    result = examine(curves=writer)
    path = HERE / "herald-results.json"
    out = json.dumps(result, indent=2, ensure_ascii=False) + "\n"
    if args.write:
        path.write_text(out)
    elif out != path.read_text():
        raise ValueError("Heralded source or arrival summary differs")
    if not writer:
        for key in (
            "histories",
            "accepted",
            "wrong_source_given_acceptance",
            "maximum_event_difference_heralded_low_high",
            "arrival_windows",
        ):
            print(key, result[key])
