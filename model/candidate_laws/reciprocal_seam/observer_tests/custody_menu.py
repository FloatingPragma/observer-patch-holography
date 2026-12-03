"""Compare independently armed custody with the native closed reservation.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import LEGACY_KERNEL_HASH as KERNEL_HASH
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import (
    NativePreparation, TABLE_HASH, build_table,
)
from model.candidate_laws.reciprocal_seam.engine import native_inputs, simulate
from model.experiments.joined_seam import custody_response as control
from model.experiments.joined_seam.program_turn import oriented_bank_rank


OUT = Path(__file__).with_name("custody-menu.json")
TRIALS, BLADES = 157, 24
NATIVE_LEVEL = 1


def detector_table(path):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == TABLE_HASH and data[:8] == b"RSCPv2\0\0"
    offset = 8 + 12**4 + 60**2 + 60 + 120 + 120 * 12
    return np.frombuffer(data, "<f8", count=120 * TRIALS * BLADES * 2,
                         offset=offset).reshape(120, TRIALS, BLADES, 2)


def controlled_relay():
    published = control.run()
    assert published["conditioned_lie_rank_with_both_programme_slots"] == 24
    reads = {}
    for key, arms in published["comparisons"].items():
        reads[key] = rows = {}
        for name, row in arms.items():
            returned = row["raw_reference_reads"]
            refused = sum(p for entry in row["first_refusals"]
                          for p in entry["refused_programme_reads"].values())
            rows[name] = {**{k: str(v) for k, v in returned.items()}, "first_refusal": str(refused)}
            assert sum(returned.values()) == sp.Rational(1, 2**36) and refused + sum(returned.values()) == 1
        # For a sharp launch only one word visits occupied port 0. Switching
        # the vacant visit leaves its ten-contact return amplitude unchanged.
        rows["tied_on"] = dict(rows["direct" if key == "launch_0" else "swapped"])
        assert rows["tied_on"]["opposite"] == "1/68719476736"
    rank = oriented_bank_rank()["booked_programme_rank"]
    assert rank == 12
    independent = sp.eye(2)
    tied = sp.ones(2, 1)
    return {"booked_reference_reads": reads, "elapsed_pi_units": 42,
            "tied_rank": tied.rank() * rank, "independent_rank": independent.rank() * rank,
            "arm_maps_by_launch_address": {"tied": [[1], [1]], "independent": [[1, 0], [0, 1]]}}


def source_peer(prep, rows, source):
    slot = int(rows[source, 23])
    return int(prep.graph[source, slot]), int(prep.reverse[source, slot])


def receipt(prep, rows, source):
    other, peer_slot = source_peer(prep, rows, source)
    r = rows[source]
    received = int(rows[other, 37 + peer_slot])
    if r[22] == 1:
        assert r[2] == 1 and received == 8 + 2 * int(r[31]) + int(r[32])
    else:
        assert (r[24:33] == 255).all() and received == 255
    return {
        "owner": source, "peer": other, "status": int(r[22]),
        "owner_gateway_slot": int(r[23]), "peer_gateway_slot": peer_slot,
        "owner_and_peer_mouths": list(map(int, (prep.ports[source, r[23]], prep.ports[other, peer_slot]))),
        "owner_signed_chart_trial_analyzer": list(map(int, r[[24, 29, 30]])),
        "owner_plus_raw_and_corrected": list(map(int, r[31:33])),
        "peer_comparison_byte": received,
        "clock_ticks_raw_and_corrected": list(map(int, np.frombuffer(r[40:44].tobytes(), "<u2"))),
    }


def winner_census(prep, rows, shutters):
    """Reconstruct priorities from the observer-visible sealed offers."""
    keys = np.array([int.from_bytes(r[14:22], "little") for r in rows])
    count = 0
    for start in range(0, len(rows), 4):
        owners = range(start, start + 4)
        eligible = [i for i in owners if shutters[i]]
        expected = max(eligible, key=lambda i: keys[i], default=None)
        acquired = [i for i in owners if rows[i, 22] == 1]
        assert len(acquired) <= 1 and (not acquired or acquired == [expected])
        count += len(acquired)
        assert all(i == expected or rows[i, 22] == 7 for i in eligible)
    return count


def native_replay(prep, probs):
    owners = len(prep.graph)
    single = {i: (1, -1, -1, -1) for i in range(owners)}
    initial = prep.run(single)
    assert (initial[:, :3] == 1).all()
    mutual = {}
    for a in range(owners):
        s = int(initial[a, 23])
        b, t = source_peer(prep, initial, a)
        mutual[a] = bool(int(initial[a, 7]) & 1 << s and int(initial[b, 7]) & 1 << t)
    acquired = winner_census(prep, initial, mutual)
    a, b = next((i, peer) for i in range(owners) if initial[i, 22] == 1
                for peer, _ in [source_peer(prep, initial, i)]
                if initial[peer, 22] == 7 and source_peer(prep, initial, peer)[0] == i)
    c = next(i for i in range(owners) if initial[i, 22] == 1 and i // 4 != a // 4)
    chart = int(initial[a, 24])
    # Select equal-length positive pulse settings by the fixed reference
    # analyzer response law, before looking at any replay's sample bits.
    positive = np.arange(1, 25, 2)
    grid = probs[chart, positive, :, 1]
    axis = int(np.argmax(np.ptp(grid, axis=0)))
    low, high = map(int, positive[[np.argmin(grid[:, axis]), np.argmax(grid[:, axis])]])
    assert low != high and float(np.ptp(grid[:, axis])) > 0.05

    def replay(overrides):
        return prep.run(single | {i: (1, t, k, -1) for i, (t, k) in overrides.items()})

    four = {}
    for i, j in product((low, high), repeat=2):
        rows = replay({a: (i, axis), b: (j, axis)})
        assert np.array_equal(rows[:, :22], initial[:, :22])
        four[i, j] = rows
    assert all(np.array_equal(four[i, low], four[i, high]) for i in (low, high))
    assert not np.array_equal(four[low, low], four[high, low])

    lower = four[low, low]
    for trial, blade in product(range(TRIALS), range(BLADES)):
        different_loser = replay({a: (low, axis), b: (trial, blade)})
        assert np.array_equal(different_loser, lower)
    arm_records = {}
    for (i, j), rows in four.items():
        granted, refused = receipt(prep, rows, a), receipt(prep, rows, b)
        assert granted["status"] == 1 and refused["status"] == 7
        arm_records[f"{i}/{j}"] = {"granted": granted, "refused": refused}
    assert len({tuple(x["granted"]["clock_ticks_raw_and_corrected"]) for x in arm_records.values()}) == 1

    # Repeat the pinned detector law on fresh simulated held-reference
    # copies. These counts are separate from the native seeded replay bytes.
    shots, seed = 32768, 2026120301
    rng = np.random.default_rng(seed)
    bound = sqrt(log(2 * len(four) / 0.01) / (2 * shots))
    bank = {}
    for i, j in four:
        hits = int(rng.binomial(shots, probs[chart, i, axis, 1]))
        bank[f"{i}/{j}"] = {"plus": hits, "minus": shots - hits, "frequency_99_familywise": [
            round(hits / shots - bound, 8), round(hits / shots + bound, 8)]}
    def interval(i, j):
        return bank[f"{i}/{j}"]["frequency_99_familywise"]
    assert max(interval(low, j)[1] for j in (low, high)) < min(interval(high, j)[0] for j in (low, high))
    assert all(interval(i, low)[0] <= interval(i, high)[1] and interval(i, high)[0] <= interval(i, low)[1]
               for i in (low, high))

    # Native v3 passes the first-origin facts into the journal, not the trial
    # controls or terminal detector legs. Check both dispatch implementations.
    digests = set()
    for rows in four.values():
        inputs = native_inputs(prep.graph, prep.reverse, rows)
        for schedule in ("distance", "descending"):
            digests.add(simulate(*inputs, schedule=schedule)["journal_sha256"])
    assert len(digests) == 1

    # Different reservation supports do allow independent trial settings.
    # This is a control with distinct sourced codes and distinct readers.
    second = replay({a: (low, axis), b: (high, axis), c: (high, axis)})
    assert np.array_equal(second[[a, b, source_peer(prep, initial, a)[0]]],
                          lower[[a, b, source_peer(prep, initial, a)[0]]])
    assert second[c, 22] == 1 and second[c, 29] == high
    other = replay({a: (low, axis), c: (low, axis)})
    assert other[c, 29] == low and not np.array_equal(second[c], other[c])
    return {"sphere_level": NATIVE_LEVEL, "owners": owners, "seed": prep.seed,
            "same_star": {"granted_owner": a, "refused_owner": b, "arms": arm_records,
                          "probability_of_corrected_plus_by_accepted_trial": {
                              str(t): float(probs[chart, t, axis, 1]) for t in (low, high)},
                          "fresh_table_detector_bank": {"trials_per_arm": shots, "seed": seed, "arms": bank},
                          "loser_settings_with_byte_identical_owner_and_peer_registers": TRIALS * BLADES},
            "exact_priority_audit": {"stars": owners // 4, "grants": acquired,
                                     "maximum_simultaneous_grants_per_star": 1},
            "same_v3_journal_sha256_in_all_four_arms_under_both_schedules": digests.pop(),
            "disjoint_star_control": {"separate_owner": c, "trial_low": receipt(prep, other, c),
                                      "trial_high": receipt(prep, second, c)}}


def run(scratch, table):
    probs = detector_table(table)
    native = NativePreparation(scratch, table, level=NATIVE_LEVEL, release="20261201-coupled-v2")
    manifest = json.loads(archived_run_path("manifest.json").read_text())
    registered = next(r for r in manifest["runs"] if r["level"] == NATIVE_LEVEL and r["seed"] == native.seed)
    assert native.untreated_hash == registered["primary_rows_sha256"] and native.kernel_hash == KERNEL_HASH
    signed = probs[:, 1:25:2, :, 1] - probs[:, 2:25:2, :, 1]
    s = np.linalg.svd(signed, compute_uv=False)
    assert float(np.min(s[:, -1])) > 0.01
    contrast = controlled_relay()
    return {"model": "Reciprocal Seam v3, registered closed terminal service", "untreated_material_sha256": native.untreated_hash,
            "inherited_kernel_sha256": KERNEL_HASH, "native_table_sha256": TABLE_HASH,
            "separately_supplied_two_custody_rounds": contrast,
            "declared_one_code_service": {"exact_rank": 12, "signed_charts_checked": len(s),
                                          "minimum_smallest_signed_response_singular_value": round(float(np.min(s[:, -1])), 10)},
            "native_reservation_test": native_replay(native, probs)}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, help="hash-verified release tables.bin")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    assert not (args.write and args.verify)
    with TemporaryDirectory(prefix="oph-custody-menu-") as work:
        work = Path(work)
        out = json.dumps(run(work, args.table or build_table(work)), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(out)
    elif args.verify:
        assert out == OUT.read_text(), "Custody comparison differs from its receipt"
        print("Verified native reservation, complete signed detector rank and tied/independent controls.")
    else:
        print(out, end="")


if __name__ == "__main__":
    main()
