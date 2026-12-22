"""Train two fixed receiver-only decisions and score independently held pure-source cohorts."""

import argparse
from collections import Counter
from functools import partial
from fractions import Fraction
import json
import math
from pathlib import Path
import struct
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from verify import CENSOR, confidence, digest, need  # noqa:E402


def trained_time(sham, release):
    counts = [Counter(r[0] for r in rows) for rows in (sham, release)]
    n = len(sham)
    advantage = 0
    delta = 0
    threshold = -1
    earlier = True
    for t in sorted(set(counts[0]) | set(counts[1])):
        delta += counts[1][t] - counts[0][t]
        if abs(delta) > advantage:
            advantage = abs(delta)
            threshold = t
            earlier = delta > 0

    def decode(row):
        return (row[0] <= threshold) == earlier

    return decode, {
        "last_included_integer": threshold,
        "release_is_earlier": earlier,
        "balanced_training_accuracy": (1 + advantage / n) / 2,
    }


def linear_score(row, weights, threshold, n):
    return 2 * n * sum(w * x for w, x in zip(weights, row[2:])) > threshold


def trained_counts(sham, release):
    n = len(sham)
    totals = []
    weights = []
    for column in range(2, 38):
        cs = [sum(x[column] for x in group) for group in (sham, release)]
        ss = sum(sum(x[column] ** 2 for x in group) for group in (sham, release))
        totals.append(sum(cs))
        variance_numerator = n * ss - sum(c * c for c in cs)
        weights.append(Fraction(cs[1] - cs[0], 2 * n * (n - 1) + variance_numerator))
    common = math.lcm(*(w.denominator for w in weights))
    integral = [w.numerator * (common // w.denominator) for w in weights]
    cut = sum(s * w for s, w in zip(totals, integral))
    decode = partial(linear_score, weights=integral, threshold=cut, n=n)
    return decode, {
        "scaled_exact_weights": [str(w) for w in weights],
        "training_sum_for_midpoint": totals,
        "scaled_cut_unnormalized": str(cut),
    }


def features(word):
    counts = []
    for block in range(12):
        triplet = [0, 0, 0]
        for tick in range(8):
            k = 4 * (8 * block + tick)
            v = int.from_bytes(word[k : k + 4], "little")
            triplet[0] += (v & ((1 << 30) - 1)).bit_count()
            triplet[1] += (v >> 30) & 1
            triplet[2] += v >> 31
        counts.extend(triplet)
    return tuple(counts)


def score(decode, held):
    success = [
        sum(int(decode(row)) == label for row in group)
        for label, group in enumerate(held)
    ]
    n = len(held[0])
    intervals = [confidence(s, n, 40, failure=0.01) for s in success]
    return {
        "correct_sham_and_release": success,
        "trials_per_setting": n,
        "balanced_accuracy": sum(success) / (2 * n),
        "held_simultaneous_99": [sum(ends) / 2 for ends in zip(*intervals)],
    }


def examine(zpath):
    arms = {}
    with ZipFile(zpath) as z:
        layout = json.loads(z.read("protocol.json"))
        need(
            layout["design_sha256"] == digest((HERE / "ACTIVE.md").read_bytes()),
            "changed decoder protocol",
        )
        for name, j in layout["jobs"].items():
            words = z.read(name + "/words")
            rows = list(struct.iter_unpack("<2H36B", z.read(name + "/records")))
            need(
                len(rows) == j["count"] == 2048 and len(words) == 8 * 384,
                "feature enrollment",
            )
            for row in rows:
                need(
                    row[1] == (1 + (row[0] - 1) // 38 if row[0] != CENSOR else 97),
                    "native wait record",
                )
                need(
                    all(
                        0 <= x <= (240 if i % 3 == 0 else 8)
                        for i, x in enumerate(row[2:])
                    ),
                    "block limits",
                )
            for i, row in enumerate(rows[:8]):
                need(
                    features(words[i * 384 : (i + 1) * 384]) == row[2:],
                    "independent word reduction",
                )
            key = j["direction"], j["source_code"], j["bridge"], j["bank"], j["release"]
            need(key not in arms, "repeated source bank")
            arms[key] = rows
    data = {}
    active = []
    need(len(arms) == 40, "missing train or held bank")
    for d in (0, 1):
        for code, cut in ((4, 0), (5, 0), (7, 0), (6, 0), (4, 1)):
            train = [arms[(d, code, cut, 0, r)] for r in (0, 1)]
            held = [arms[(d, code, cut, 1, r)] for r in (0, 1)]
            res = {}
            for label, fit in (
                ("first_internal", trained_time),
                ("36_clock_counts", trained_counts),
            ):
                read, cal = fit(*train)
                held_score = score(read, held)
                if (
                    held_score["held_simultaneous_99"][0] > 0.5
                    and code != 6
                    and not cut
                ):
                    active.append([d, code, label])
                if cut:
                    low, high = held_score["held_simultaneous_99"]
                    need(
                        low <= 0.5 <= high, "protected cut contradicts held classifier"
                    )
                if code == 6:
                    need(
                        held_score["held_simultaneous_99"][0] > 0.5,
                        "quiet positive control failed",
                    )
                res[label] = {"training": cal, "held": held_score}
            data[f"d{d}-c{code}-b{cut}"] = res
    return {
        "histories": sum(len(v) for v in arms.values()),
        "held_per_group": 4096,
        "native_board_sha256": layout["board_sha256"],
        "records_sha256": digest(zpath.read_bytes()),
        "design_sha256": layout["design_sha256"],
        "groups": data,
        "resolved_always_active": active,
        "definition": "A held 99 percent simultaneous lower endpoint above one half establishes the specified observer's private channel.",
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    report = examine(HERE / "active-records.zip")
    path = HERE / "active-results.json"
    output = json.dumps(report, indent=2, ensure_ascii=False) + "\n"
    if a.write:
        path.write_text(output)
    elif path.read_text() != output:
        raise ValueError("Source-specific held receiver results differ")
    print(
        "Held histories",
        report["histories"] // 2,
        "resolved active-arm decoding",
        report["resolved_always_active"],
    )
    for key, g in report["groups"].items():
        print(
            key,
            [
                (
                    label,
                    r["held"]["balanced_accuracy"],
                    r["held"]["held_simultaneous_99"],
                )
                for label, r in g.items()
            ],
        )
