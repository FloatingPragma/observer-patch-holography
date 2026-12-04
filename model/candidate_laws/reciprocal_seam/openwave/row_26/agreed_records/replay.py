"""Pull the opening-score, load transfer and clock report back to the same six-owner Book."""

import argparse
import json
import subprocess
from fractions import Fraction as Q
from math import log
from pathlib import Path
from struct import unpack_from

from ....electric import repair_terms
from ..causal_stationarity.shared_birth_diamond import (
    ARCHIVE,
    mounted_rows,
    enrolled_graph,
    MANIFESTS,
    inventory,
    relay,
)
from ..four_routes.guards import (
    SHARED,
    BIRTHS,
    census,
    coarse_rule,
    load,
    shared_source,
)
from ..signed_loop import require

HERE = Path(__file__).resolve().parent
GUARD, EXTERIOR, PRIVATE = 1597173357, 1597173359, 1597173370
REFERENCE = Q(6, 11)


def read_kernel():
    native = json.loads(
        subprocess.check_output(["node", str(HERE / "kernel.mjs")], text=True)
    )

    def projection(left, right):
        return sorted(
            (load(i), load(k), j, w)
            for i, k, j, w in native["columns"][f"{left},{right}"]
        )

    representatives = (0, 4, 6)
    for a in range(7):
        for b in range(7):
            require(
                projection(a, b)
                == projection(representatives[load(a)], representatives[load(b)]),
                "Different transfer record for a fine single",
            )
            # Check that changing the pre-existing seam flux changes neither the
            # local stock outcomes nor the transported current j = F_after-F_before.
            for prior in (Q(0), Q(7, 3)):
                expected = [
                    (
                        t.left,
                        t.right,
                        t.flux - t.prior_flux,
                        4 * t.amplitude**2,
                    )
                    for t in repair_terms(a, b, prior)
                ]
                data = native["columns"][f"{a},{b}"]
                require(
                    sorted(expected) == sorted(map(tuple, data))
                    and sum(r[3] for r in data) == 4,
                    "Native branch or probability mismatch",
                )
    return native


def agreement_book(row, rule):
    ref = shared_source(row, rule)
    original, accepted = census(SHARED, BIRTHS, rule)
    peers = enrolled_graph(row)
    left, right = row(GUARD), row(EXTERIOR)
    gslot = left[0].index(EXTERIOR)
    eslot = right[0].index(GUARD)

    def rank(rec, i):
        return unpack_from("<H", rec, 8 + 2 * i)[0]

    require(
        EXTERIOR in peers(GUARD).values()
        and GUARD in peers(EXTERIOR).values()
        and rank(left[1], gslot) == rank(right[1], eslot) == 13
        and right[1][0] == 1,
        "Different subsequent native comparison",
    )
    require(
        all(rank(right[1], i) >= 13 for i in peers(EXTERIOR))
        and {rank(left[1], i) for i in peers(GUARD)} == {5, 7, 13},
        "An additional contact could have changed the held stocks",
    )
    calibration = {}
    for a in (BIRTHS[0][0], BIRTHS[1][0], GUARD):
        links, record = row(a)
        slot = int(record[23])
        b = links[slot]
        back, next_record = row(b)
        peer_word = int(next_record[37 + back.index(a)])
        require(record[22] == 1, "Original clock missing")
        code = (
            8 | (int(record[31]) << 1) | int(record[32])
            if record[2] == 1
            else 16 | ((int(record[35]) & 1) << 1) | (int(record[36]) & 1)
        )
        require(peer_word == code, "The sibling did not receive the handled mark")
        calibration[str(a)] = {
            "receiver": b,
            "chart": int(record[24]),
            "trial": int(record[29]),
            "outbound_exposure_pi_over_six": unpack_from("<H", record, 40)[0],
            "return_exposure_pi_over_six": unpack_from("<H", record, 42)[0],
            "paired_quadrature_bits": int(record[33]),
            "receiver_word": peer_word,
        }
    guard = calibration[str(GUARD)]
    require(
        guard["receiver"] == EXTERIOR
        and guard["outbound_exposure_pi_over_six"] == 98
        and guard["return_exposure_pi_over_six"] == 182,
        "Different terminal chart or clock",
    )
    require(
        all(
            p["outbound_exposure_pi_over_six"] == 98
            and p["return_exposure_pi_over_six"] == 182
            for p in calibration.values()
        ),
        "Unmatched reference hands",
    )
    # Birth A uses its formed partner. Birth B uses a fixed outside single.
    # Original singles cannot form on any primary comparison.
    require(
        calibration[str(BIRTHS[0][0])]["receiver"] == BIRTHS[0][1]
        and row(calibration[str(BIRTHS[1][0])]["receiver"])[1][0] == 1,
        "Reference clocks lack a protected receiver",
    )
    return original["owners"], accepted, ref, calibration


def release_read(native, guard, challenge):
    # The representative single gives the same projected records as each of
    # the five single labels; every detailed column is verified in read_kernel.
    labels = (0, 4, 6)
    values = native["columns"][f"{labels[guard]},{labels[challenge]}"]
    moved = Q(0)
    current = Q(0)
    squared = Q(0)
    for a, b, j, q in values:
        weight = Q(q, 4)
        change = load(b) - challenge
        require(
            load(a) - guard == -change, "The owners disagree on the material transfer"
        )
        moved += weight * abs(change)
        current += weight * change
        squared += weight * Q(j * j, 2)
    return (moved, current, squared)


def distant_witnesses(row, owners, accepted, rule):
    peers = enrolled_graph(row)
    distances = inventory(GUARD, peers, stop=4)
    original = tuple(int(row(a)[1][0]) for a in owners)
    lit = list(original)
    lit[owners.index(GUARD)] = 2
    require(
        original in accepted
        and tuple(lit) in accepted
        and accepted[original][0] == accepted[tuple(lit)][0],
        "Changed word outside the admitted source family",
    )
    # The only modified home has just three incident contacts, no strict
    # service in either arm. Check every original input and reproduce the new
    # local trace. A quiet departure cannot change any other settled stock.
    links, r = row(GUARD)
    trace = []
    for slot, peer in peers(GUARD).items():
        w = int(r[4 + slot])
        back, s = row(peer)
        other = int(s[4 + back.index(GUARD)])
        rank = unpack_from("<H", r, 8 + 2 * slot)[0]
        peerload = (w >> 2) & 3
        require(
            (w & 3) == 1
            and w >> 4 == 0
            and other == ((w & 3) * 4 + peerload)
            and rule[2, peerload] == (2, peerload),
            "Changed guard displaces an outside stock",
        )
        trace.append((rank, peer, peerload))

    def changed(a):
        links, r = row(a)
        if a == GUARD:
            r = r.copy()
            r[0] = 2
        return links, r

    witnesses = []
    for d in (3, 4):
        home = next(
            a
            for a in sorted(distances)
            if distances[a] == d
            and row(a)[1][22] == 1
            and row(a)[0][row(a)[1][23]] not in (GUARD, EXTERIOR)
        )
        depth = inventory(home, peers, stop=8)
        arms = [
            relay(home, depth, read, peers, lambda a, b: 0, stop=8)[0]
            for read in (row, changed)
        ]
        require(
            all(set([*owners, EXTERIOR]) <= set(arm) for arm in arms),
            "Distant reader cannot infer the whole local preparation",
        )
        require(
            arms[0].keys() == arms[1].keys()
            and all(arms[0][a] == arms[1][a] for a in arms[0] if a != GUARD)
            and arms[0][GUARD][:2] == arms[1][GUARD][:2],
            "Different shared ingress",
        )
        rec = row(home)[1]
        receiver = row(home)[0][rec[23]]
        recip = row(receiver)
        copy = int(recip[1][37 + recip[0].index(home)])
        code = (
            (8 | int(rec[31]) << 1 | int(rec[32]))
            if rec[2] == 1
            else (16 | ((int(rec[35]) & 1) << 1) | (int(rec[36]) & 1))
        )
        require(copy == code, "Distant receiver lacks the reciprocal copy")
        witnesses.append(
            {
                "home": home,
                "receiver": receiver,
                "report_steps_from_guard": d,
                "observed_guard_ordinary_changed": [arm[GUARD] for arm in arms],
                "outbound_return_exposures": [
                    unpack_from("<H", rec, 40)[0],
                    unpack_from("<H", rec, 42)[0],
                ],
                "hand_bits": int(rec[33]),
                "paired_receiver_word": copy,
            }
        )
    return {
        "ordinary_opening": original,
        "changed_opening": lit,
        "common_guard_contacts": sorted(trace),
        "outside_clock_witnesses": witnesses,
    }


def measure(archive):
    native = read_kernel()
    rule = coarse_rule()
    results = []
    for radius in (3000, 7904):
        row = mounted_rows(archive, radius)
        owners, accepted, ref, clocks = agreement_book(row, rule)
        sample = []
        for w, (signs, weight) in sorted(accepted.items()):
            g = w[owners.index(GUARD)]
            v = w[owners.index(PRIVATE)]
            # Both strict births consume all four endpoint extremes. Every
            # other earlier comparison is quiet on this event: verify per word.
            final = dict(zip(owners, w, strict=True))
            strict = []
            for a, b in SHARED:
                read = final[a], final[b]
                final[a], final[b] = rule[read]
                if read != (final[a], final[b]):
                    strict.append((a, b))
            require(
                strict == list(BIRTHS) and final[GUARD] == g and final[PRIVATE] == v,
                "Different guard exit",
            )
            ext = int(g != 1) + int(v != 1)
            p = Q(weight, 132)
            require(
                p == Q(25, 132) / 5**ext,
                "Opening score does not factor over the two retained guards",
            )
            # With a single exterior neighbour, the last native comparison
            # leaves both stocks intact. The same acquired grant and chart
            # qualify a single guard. An extreme has no terminal payload.
            require(
                release_read(native, g, 1) == (0, 0, 0), "Guard moved in ordinary read"
            )
            sample.append(
                {
                    "opening": w,
                    "signs": signs,
                    "weight": weight,
                    "guard": g,
                    "shared_single_report": int(g == 1),
                    "extreme_count": ext,
                    "by_exterior_challenge": [
                        release_read(native, g, b) for b in range(3)
                    ],
                }
            )
        results.append(
            (
                sample,
                clocks,
                ref["native_service_ranks"],
                ref["observer0_archived_opening"],
                distant_witnesses(row, owners, accepted, rule),
            )
        )
    require(results[0] == results[1], "Nested cuts disagree")
    sample, clocks, ranks, opening, witnesses = results[0]
    conditional_counts = {}
    for agree in (True, False):
        bin_words = [w for w in sample if (w["signs"][0] == w["signs"][1]) == agree]
        totals = [
            len(bin_words),
            sum(w["weight"] for w in bin_words),
            sum(w["weight"] * (2 - w["extreme_count"]) for w in bin_words),
        ]
        require(totals == ([8, 72, 120] if agree else [4, 60, 110]), "Wrong word bin")
        conditional_counts["agreement" if agree else "opposition"] = totals
    by_word = {"".join(map(str, w["opening"])): w for w in sample}
    control_words = ("202102", "202201")
    private_extreme, common_extreme = [by_word[key] for key in control_words]
    require(
        private_extreme["weight"] == common_extreme["weight"]
        and private_extreme["signs"] == common_extreme["signs"]
        and private_extreme["shared_single_report"] == 1
        and common_extreme["shared_single_report"] == 0,
        "Equal-score clock control failed",
    )
    rows = {}
    for x in (Q(1, 4), Q(1, 2), REFERENCE, Q(3, 4), Q(1)):
        weights = [
            Q(w["weight"], 72) * x
            if w["signs"][0] == w["signs"][1]
            else Q(w["weight"], 60) * (1 - x)
            for w in sample
        ]
        require(sum(weights) == 1, "Preparations not normalized")

        def mean(read):
            return sum(p * read(w) for p, w in zip(weights, sample, strict=True))

        def held(b, i):
            return mean(lambda w: w["by_exterior_challenge"][b][i])

        delivered = mean(lambda w: w["shared_single_report"])
        missing = 1 - delivered
        squared = (held(0, 2) + held(2, 2)) / 2
        require(
            missing == x / 6
            and held(0, 1) == x / 12
            and held(2, 1) == -x / 12
            and held(1, 0) == 0
            and squared == 3 * x / 16,
            "Source, native electrical transfer or witnessed clock prediction fails",
        )
        counts = mean(lambda w: w["extreme_count"])
        require(counts == (1 + x) / 6, "Private and common extreme counts differ")
        entropy = -sum(float(p) * log(float(p)) for p in weights if p)
        rel = sum(
            float(p) * log(float(p / Q(w["weight"], 132)))
            for p, w in zip(weights, sample, strict=True)
            if p
        )
        rows[str(x)] = {
            "both_signs_assumed_formed": True,
            "probability_witness_gets_report": str(delivered),
            "probability_unbooked": str(missing),
            "terminal_ticks_relative_to_ordinary_per_primary_contact": str(
                delivered / (1 - REFERENCE / 6)
            ),
            "primary_opportunity_ticks_relative_to_ordinary": 1,
            "mean_exterior_load_gain_vacant_single_double": [
                str(held(b, 1)) for b in range(3)
            ],
            "mean_squared_transferred_charge_over_two": str(squared),
            "entropy_nats": entropy,
            "relative_entropy_to_ordinary_nats": rel,
            "mean_opening_score_nats": log(132 / 25) + float(counts) * log(5),
        }
        require(
            abs(rows[str(x)]["mean_opening_score_nats"] - entropy - rel) < 1e-14,
            "Finite entropy identity failed",
        )
    return {
        "release": "20261203-electric-seams-v1",
        "manifests": MANIFESTS,
        "wasm_sha256": native["digest"],
        "collider_electric_reader_sha256": native["readerDigest"],
        "owners": owners,
        "shared_guard": GUARD,
        "exterior_witness": EXTERIOR,
        "private_guard": PRIVATE,
        "native_source_ranks": ranks,
        "next_guard_contact_rank": 13,
        "archived_opening": opening,
        "native_terminal_records": clocks,
        "held_common_guard_switch": witnesses,
        "bin_word_count_weight_and_weighted_guard_singles": conditional_counts,
        "opening_words": sample,
        "same_score_same_signs_different_delivery": control_words,
        "portfolio_predictions": rows,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    out = json.dumps(measure(args.archive), default=str, indent=2) + "\n"
    if args.verify:
        require(
            out == (HERE / "receipt.json").read_text(),
            "Source or receiver receipt changed",
        )
        print(
            "Verified the common-source score, signed free transfers and native clock delivery on both cuts."
        )
    else:
        print(out, end="")
