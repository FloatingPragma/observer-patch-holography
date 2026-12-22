"""Independent standard-library decoder for the two archived parity experiments."""

import argparse
from fractions import Fraction
import gzip
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
FAMILY = 32768


def radius(n):
    return math.sqrt(math.log(2 * FAMILY / 0.01) / (2 * n))


def zero_upper(n):
    return -math.expm1(math.log(0.01 / FAMILY) / n)


def characters():
    """Exact class arithmetic in Z[phi], phi² = 1+phi, for the two wired triplets."""

    def mul(x, y):
        a, b = x
        c, d = y
        return a * c + b * d, a * d + b * c + b * d

    classes = (1, 15, 20, 12, 12)
    square = (0, 0, 2, 4, 3)
    first = ((3, 0), (-1, 0), (0, 0), (0, 1), (1, -1))
    second = (*first[:3], first[4], first[3])
    mixed = [mul(a, b) for a, b in zip(first, second)]
    values = []
    for triple in (first, second):
        for sign in (-1, 1):
            terms = []
            for i, x in enumerate(triple):
                sq = mul(x, x)
                char = tuple(
                    Fraction(sq[k] + sign * triple[square[i]][k], 2) for k in range(2)
                )
                terms.append(mul(mixed[i], char))
            scalar, golden = (
                sum(n * v[k] for n, v in zip(classes, terms)) / 60 for k in (0, 1)
            )
            assert golden == 0 and scalar in (0, 1)
            values.append(int(scalar))
    assert values == [0, 1, 0, 1]
    return values


def decode(bank):
    n = sum(bank)
    assert len(bank) == 2 * 3 * 81 and all(isinstance(k, int) and k >= 0 for k in bank)
    total = [0] * 3
    double = [0] * 3
    active = deadlines = 0
    for index, count in enumerate(bank):
        code, o = divmod(index, 81)
        h, pointer = divmod(code, 3)
        a, b, c, d = o // 27, (o // 9) % 3, (o // 3) % 3, o % 3
        if (a < 2 and c < 2 and a != c) or (b < 2 and d < 2 and b != d):
            assert count == 0
        active += h * count
        if 2 in (a, b, c, d):
            deadlines += count
        elif h:
            total[pointer] += count
            double[pointer] += count * (a == b == 1)
    assert abs(active / n - 0.5) <= radius(n)
    return total, double, deadlines


def parity_report(packet):
    studies = packet["subjects"]
    n = packet["starts"]
    assert len(studies) == 23 and n == 2**20
    calibration = {
        "native": [0, 0, 0, 0, 0],
        "common": [5 / 18, 0, 5 / 18, 5 / 18, 0],
        "seam": [1 / 2, 1 / 3, 1 / 2, 1 / 2, 1 / 3],
        "environment": [1 / 2, 1, 1 / 2, 1 / 2, 1],
    }
    methods = ("separate", "retained", "record_address", "erase_read", "erase_correct")
    science = {
        k: []
        for k in (
            "separate",
            "retained",
            "record_address",
            "erase_read",
            "erase_correct",
            "edge_late",
        )
    }
    lost = count = 0
    min_active = n
    natural, additional = 0, 0
    for name, subject in studies.items():
        if name != "nine_orbital_standards":
            if name.startswith("13/0/"):
                additional += 1
            else:
                natural += 1
        for service, predictions in calibration.items():
            for method, pred in zip(methods, predictions):
                entry = subject["banks"][service + "/" + method]
                exact = entry["negative_double"]
                if name == "nine_orbital_standards":
                    assert abs(exact - pred) < 2e-12
                for bank in entry["draws"]:
                    assert sum(bank) == n
                    tot, yes, timeout = decode(bank)
                    mid = sum(yes) / sum(tot)
                    assert abs(mid - exact) <= radius(sum(tot))
                    assert abs(timeout / n - (1 - packet["ready"] ** 4)) <= radius(n)
                    for q, (k, m) in enumerate(zip(yes, tot)):
                        ideal = entry["negative_bins"][q]
                        if m:
                            assert sum(ideal) > 0 and abs(
                                k / m - ideal[3] / sum(ideal)
                            ) <= radius(m)
                    if name != "nine_orbital_standards":
                        if service == "common":
                            science[method].append(mid)
                        if service == "seam" and method == "retained":
                            science["edge_late"].append(mid)
                        if service == "common" and method in (
                            "retained",
                            "erase_correct",
                        ):
                            assert sum(yes) == 0
                            count += sum(tot)
                            min_active = min(min_active, sum(tot))
                        if service == "environment" and method in (
                            "retained",
                            "erase_correct",
                        ):
                            assert sum(yes) == sum(tot)
                    lost += timeout
        assert len(subject["banks"]) == 20
    assert (natural, additional) == (18, 4)
    results = {arm: [min(v), max(v)] for arm, v in science.items()}
    return {
        "all_original_starts": len(studies) * 20 * 2 * n,
        "terminal_deadlines": lost,
        "double_mark_ranges_all_22": results,
        "protected_complete_negative": count,
        "max_per_source_protected_zero_upper": zero_upper(min_active),
        "character_multiplicities_alternating_symmetric": characters(),
    }


def purity_report(packet):
    mids = {s: [] for s in ("seam", "seam_scrambled", "environment")}
    enrolled = {s: 0 for s in mids}
    mismatch = {s: 0 for s in mids}
    low = []
    assert len(packet["sources"]) == 22
    for source, arms in packet["sources"].items():
        assert arms["seam"]["one_copy"] == arms["seam_scrambled"]["one_copy"]
        for arm, bins in arms.items():
            one = bins["one_copy"]
            for bank in bins["draws"]:
                n = packet["starts"]
                assert sum(bank) == n and len(bank) == 68 and bank[63] == 0
                assert all(isinstance(k, int) and k >= 0 for k in bank)
                for i in range(64):
                    if i != 63:
                        assert abs(bank[i] / n - one[i // 8] * one[i % 8]) <= radius(n)
                k = sum(bank[-4:])
                assert abs(k / n - one[7] ** 2) <= radius(n)
                if arm == "native":
                    assert k == 0
                    continue
                opposite = bank[-3] + bank[-2]
                if arm == "seam":
                    assert opposite == 0
                else:
                    assert k and abs(opposite / k - 1 / 3) <= radius(k)
                if k:
                    mids[arm].append(opposite / k)
                    assert abs(
                        bank[-1] / k - (1 / 4 if arm == "seam" else 1 / 6)
                    ) <= radius(k)
                low.append(k)
                enrolled[arm] += k
                mismatch[arm] += opposite
    return {
        "all_original_starts": len(packet["sources"]) * 4 * 2 * packet["starts"],
        "enrolled": enrolled,
        "opposite_signs": mismatch,
        "min_enrolled_changed_arms": min(low),
        "opposite_rate_ranges": {k: [min(v), max(v)] for k, v in mids.items()},
    }


def environment_report(packet):
    counters = {name: [0, 0, 0, 0] for name in ("native", "three", "five")}
    assert len(packet["sources"]) == 22
    for studies in packet["sources"].values():
        for arm, banks in studies.items():
            for bank in banks:
                n = packet["starts"]
                assert len(bank) == 32 and sum(bank) == n
                live = double = odd = nonscalar = 0
                for i, k in enumerate(bank):
                    assert isinstance(k, int) and k >= 0
                    h = i // 16
                    label = (i // 4) % 4
                    minus = (i // 2) % 2
                    scalar = i % 2
                    assert not (minus and scalar and k)
                    if k and h == 0:
                        assert label in (1, 2) and (minus, scalar) == (0, 1)
                    if h:
                        live += k
                        double += k * (label == 3)
                        odd += k * minus
                        nonscalar += k * (1 - scalar)
                        if k:
                            if arm == "native":
                                assert label in (1, 2) and (minus, scalar) == (0, 1)
                            else:
                                assert label == 3 and (minus, scalar) == (
                                    int(arm == "three"),
                                    0,
                                )
                assert abs(live / n - 0.5) <= radius(n)
                for j, nread in enumerate((live, double, odd, nonscalar)):
                    counters[arm][j] += nread
    return {
        "all_original_starts": 22 * 3 * 2 * packet["starts"],
        "active_double_negative_aux_swap_nontrivial_aux": counters,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()

    def read(name):
        return json.loads(gzip.decompress((HERE / name).read_bytes()))

    out = {
        "parity": parity_report(read("counts.json.gz")),
        "purity": purity_report(read("purity_counts.json.gz")),
        "auxiliary": environment_report(read("environment_counts.json.gz")),
    }
    target = HERE / "results.json"
    if opts.write:
        target.write_text(json.dumps(out, indent=2) + "\n")
    elif json.loads(target.read_bytes()) != out:
        raise ValueError("Archived results changed")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
