"""Independent threshold and independent-pilot audit, no imports of candidate or producer code."""

import argparse
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path


def eq(a, b, d=2e-11):
    if abs(a - b) > d:
        raise ValueError(f"mismatch: {a} vs {b}")


def cross(a, b):
    return [
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    ]


def axis(a, b, s):
    w = [
        math.pi / 5 * (s * (x + y) / 4 + s * s * z / 8)
        for x, y, z in zip(a, b, cross(a, b))
    ]
    g = math.hypot(*w)
    return ([x / g for x in w] if g else [0] * 3), g


phi = (1 + math.sqrt(5)) / 2
a, b, c = (0, 1, phi), (1, phi, 0), (phi, 0, 1)
ref, gap = axis(b, c, math.sqrt(2))
norm = math.hypot(ref[0], ref[1])
x = (ref[1] / norm, -ref[0] / norm, 0)
y = cross(ref, x)
cold = [(i + 1j * j) / math.sqrt(2) for i, j in zip(x, y)]
rays = [cold, ref, [z.conjugate() for z in cold]]


@lru_cache(None)
def native(s):
    u, g = axis(a, b, s)

    def rotated(v):
        moment = sum(i * j for i, j in zip(u, v))
        return [
            math.cos(g) * x - math.sin(g) * y + (1 - math.cos(g)) * z * moment
            for x, y, z in zip(v, cross(u, v), u)
        ]

    return [
        [sum(x.conjugate() * y for x, y in zip(w, rotated(v))) for v in rays]
        for w in rays
    ]


def delta(s):
    u, g = axis(a, b, s)
    return (1 - math.cos(g)) * (1 - sum(x * y for x, y in zip(u, ref)) ** 2)


@lru_cache(None)
def mean_delta(m, probs):
    if m is None:
        a, b, c = probs
        return delta(math.sqrt(2 * min(1, max(0, 2 * c - a - b))))

    def binom(p):
        return [
            (i, math.comb(m, i) * (p**i) * (1 - p) ** (m - i))
            for i in range(m + 1)
            if (p != 0 or i == 0) and (p != 1 or i == m)
        ]

    like = defaultdict(float)
    pa, pb, pc = probs
    for (i, x), (j, y) in itertools.product(binom(pa), binom(pb)):
        like[i + j] += x * y
    return sum(
        v * w * delta(math.sqrt(2 * max(0, min(m, 2 * j - i)) / m))
        for i, v in like.items()
        for j, w in binom(pc)
    )


def spec(n, k, layout, s):
    U = native(s)
    G = [abs(U[i][0]) ** 2 for i in range(3)]
    # The total-energy projector commutes with SWAP. Summing live signs before
    # reading it reduces the spectrum to a common local rotation of the two hot
    # labels, convolved with the two rotated cold ports in the split arm.
    blank = [1.0]
    if layout == "split":
        blank = [
            sum(
                G[i] * G[j]
                for i, j in itertools.product(range(3), repeat=2)
                if i + j == h
            )
            for h in range(5)
        ]
    bins = [0.0] * (2 * n + 5)
    for m in range(3):
        if not (m <= k and 2 - m <= n - k):
            continue
        prior = math.comb(k, m) * math.comb(n - k, 2 - m) / math.comb(n, 2)
        first, second = [(1, 1), (1, 2), (2, 2)][m]
        for i, j in itertools.product(range(3), repeat=2):
            amp = (
                U[i][first] * U[j][second]
                if first == second
                else (U[i][first] * U[j][second] + U[i][second] * U[j][first])
                / math.sqrt(2)
            )
            for d, x in enumerate(blank):
                bins[n - 2 + k - m + i + j + d] += prior * abs(amp) ** 2 * x
    return bins


def check_threshold(t, fresh=False):
    rates = {
        "pair_joined": F(1, 384),
        "pair_cell_fragments": F(1, 6144),
        "pair_cell_reassociation": F(1, 98304),
        "pair_federation_fragments": F(1, 98304),
        "lower_pair_compact": F(1, 4),
        "lower_pair_dissociated": F(1, 64),
        "four_core_plus_two": F(1, 262144),
        "older_six_first_triplet": F(6365529, 17592186044416) / 4**7,
    }
    observed = (
        t["controls"]["fresh_delivered_outcomes"]
        if fresh
        else t["route_instrument_per_original_offer"]
    )
    if observed != [0.5, 0.25, 0.25]:
        raise ValueError(
            "independent hot-to-cold arrival prediction fails on fresh delivery"
        )
    for key, y in rates.items():
        assert F(t["theory"][key]["finished_per_original"]) == y
    assert t["controls"]["fresh_delivered_outcomes"] == [0.5, 0.5, 0]
    assert t["controls"]["unread_vs_dephased_conditional_equal_X_parity"] == [1.0, 0.5]
    assert t["controls"][
        "tag_exchange_bins_plus_other_plus_daughter_minus_other_minus_daughter"
    ] == {"untagged exterior": [1, 0, 0, 0], "tagged exterior": [0.25] * 4}
    assert F(
        t["independent_pilot"][
            "native_lower_pair_compact_and_two_transfers_per_original"
        ]
    ) == F(1, 512)
    assert set(t["positive_booking_for_each_aa_bb"].values()) == {0}
    result = {}
    for seed, rows in t["stations"].items():
        low = None
        for name, proj in rows.items():
            if name not in rates:
                continue
            if "number_finished" in proj:
                if name == "older_six_first_triplet":
                    assert proj["number_finished"] == 0
                else:
                    assert proj["number_finished"] > 80
                continue
            energy = 2 if name.startswith("lower") else 3
            for read, row in proj.items():
                counts = row["outcomes"]
                rel = row["starts_and_route"]
                start = rel["source"]
                start = (
                    sum(next(iter(start.values())))
                    if isinstance(next(iter(start.values())), list)
                    else next(iter(start.values()))
                )
                assert start == t["original_starts_per_independent_terminal_setting"]
                count = sum(counts)
                assert count == rel["number_finished"]
                if read in ("X", "Y"):
                    predicted = (math.cos(energy * gap), math.sin(energy * gap))[
                        read == "Y"
                    ]
                    allowance = math.sqrt(2 * math.log(1024 / 0.01) / count)
                    eq((counts[0] - counts[1]) / count, predicted, allowance)
                if read == "two_three_four_energy_units":
                    assert counts[energy - 2] == count
                if read == "daughter_arrival_X_equal_different" and energy == 3:
                    assert counts[1] == 0
                if (
                    name == "lower_pair_dissociated"
                    and read == "two_three_four_energy_units"
                ):
                    low = count
        if "beta_dictionary_wait" in rows:
            for name, arm in rows["beta_dictionary_wait"].items():
                hits = arm["first_daughter_Z3_per_reference_tick"]
                n = sum(hits) + arm["surviving_Z2"]
                p = 0 if name.startswith("untagged") else 0.5
                stride = 2 if "every 2" in name else 1
                for i, count in enumerate(hits, 1):
                    eq(
                        count / n,
                        (p * (1 - p) ** (i // stride - 1) if i % stride == 0 else 0),
                        0.008,
                    )
        result[seed] = {
            "low_edge_dissociations": low,
            "six_source_final_count": rows["four_core_plus_two"]["number_finished"],
            "six_original_final_count": rows["older_six_first_triplet"][
                "number_finished"
            ],
            "separate_pilot_endpoint_count": rows["independent_pilot_lower_pair"][
                "joint_original_starts_ending_at_lower_edge"
            ],
        }
    return result


def check_common(nu):
    maxes = {}
    rows = nu["matched_calorimeter"]
    for style, d in rows.items():
        m = None if style == "mean" else int(style)
        independent = {}
        for text, observed in d["rungs"].items():
            n, k = map(int, text.split(","))
            z = k / n
            pm = z * (1 - z)
            predicted = 2 * (
                (1 - z) * mean_delta(m, (pm, 0.0, 0.5))
                + z * mean_delta(m, (pm, pm, pm))
            )
            eq(predicted, observed, 4e-12)
            independent[text] = predicted
        mev = {k: v * 2.2245662 / independent["2,1"] for k, v in independent.items()}
        for key, v in mev.items():
            eq(v, d["pulse_as_separation_MeV"][key], 2e-10)
        maxes[style] = max(mev.values())
    r = nu["native_four_port_stations"]
    nshots = r["original_starts_per_arm"]
    nbank = r["copies_per_sign_bank"]
    valid = 0
    heralds = {}
    ranges = {}
    for populations in nu["independent_sign_labs"].values():
        for name, (live, fresh) in {
            "low_high": (0, 0.25),
            "trace": (0, 1 / 3),
            "cyclic": (0.5, 1 / 3),
        }.items():
            for kind, expected in [("live_minus", live), ("fresh_minus", fresh)]:
                neg, pos = populations[name][kind]
                eq(
                    neg / (neg + pos),
                    expected,
                    math.sqrt(math.log(8192 / 0.01) / (2 * (neg + pos))),
                )
    for seed, bank in r["stations"].items():
        arr = {}
        measurements = {}
        for tag, arms in bank.items():
            n, k = map(int, tag.split(","))
            for arm, entry in arms.items():
                aa, bb, ab = entry["minus_AA_BB_AB"]
                setting = math.sqrt(2 * min(1, max(0, (2 * ab - aa - bb) / nbank)))
                eq(setting, entry["posted_s"], 2e-13)
                bins = spec(n, k, arm, setting)
                out = entry["complete_energy_counts_from_heralds"]
                for actual, p, count in zip(
                    entry["energy_distribution_given_herald"], bins, out, strict=True
                ):
                    eq(actual, p, 4e-12)
                    eq(
                        count / sum(out),
                        p,
                        math.sqrt(math.log(2048 / 0.01) / (2 * sum(out))),
                    )
                    valid += 1
                assert sum(out) + sum(entry["first_refusals_then_elsewhere"]) == nshots
                arr[tag + arm] = sum(out)
                span = 8 + min(n - 2, k) - max(0, k - 2)
                initial_mean = sum(i * v for i, v in enumerate(out)) / sum(out)
                error = span * math.sqrt(math.log(8192 / 0.01) / (2 * sum(out)))
                measurements[tag, arm] = (initial_mean, error)
        heralds[seed] = [
            min(z for x, z in arr.items() if x[0] == "4"),
            max(z for x, z in arr.items() if x[0] == "4"),
        ]

        def observed_difference(tag):
            j, ej = measurements[tag, "joined"]
            t, et = measurements[tag, "split"]
            return t - j - et - ej, t - j + et + ej

        anchor = observed_difference("2,1")
        tritium = observed_difference("3,0")
        ranges[seed] = [
            (2.2245662 - 4e-7) * tritium[0] / anchor[1],
            (2.2245662 + 4e-7) * tritium[1] / anchor[0],
        ]
        assert (
            ranges[seed][0] > 6.2572301 + 4e-7
            and ranges[seed][0] < maxes["mean"] < ranges[seed][1]
        )
    return {
        "counted_tritium_assignment_intervals_MeV": ranges,
        "max_MeV_by_pilot": maxes,
        "independently_reconstructed_population_bins": valid,
        "four_mark_herald_range": heralds,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repository", type=Path, help="root of the source snapshot")
    parser.add_argument(
        "--mutate",
        action="store_true",
        help="read the fresh-delivery instrument in the native transfer test",
    )
    args = parser.parse_args()
    source = args.repository / "model/candidate_laws/mamenas_visser/openwave"
    nuclear = source / "row_17/threshold_audit/results.json"
    pilots = source / "observer_metrology/booking_calibration/OW17.json"
    try:
        result = {
            "threshold": check_threshold(json.loads(nuclear.read_text()), args.mutate),
            "bank": check_common(json.loads(pilots.read_text())),
        }
    except ValueError as error:
        raise SystemExit("FAIL: " + str(error))
    print(json.dumps(result, indent=2))
