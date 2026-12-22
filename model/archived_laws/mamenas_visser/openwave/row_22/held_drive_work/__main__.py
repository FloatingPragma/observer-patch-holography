"""Meter supported controller prices for the same archived held pair."""

import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..held_work import __main__ as hold
from ..interacting_link import measure as link
from ..interacting_link import transported_discharge as transport
from ..ranged_extraction import __main__ as ranged

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
WAITS = (0, 128, 512)
SEEDS = (222101, 222119)
STARTS = 2**42
EPS = 3e-12
LEVELS = 7
BATTERY_START = 4
RUNGS = np.add.outer(np.arange(3), np.arange(3)).ravel()
TOTAL = np.add.outer(RUNGS, np.arange(LEVELS)).ravel()


def lift(turn):
    """A finite unitary with exact blockwise energy conservation."""
    result = np.eye(9 * LEVELS, dtype=complex)
    for energy in range(TOTAL.max() + 1):
        slots = np.flatnonzero(TOTAL == energy)
        if len(slots) == 9:
            np.testing.assert_array_equal(slots // LEVELS, np.arange(9))
            result[np.ix_(slots, slots)] = turn
    np.testing.assert_allclose(result.conj().T @ result, np.eye(len(TOTAL)), atol=EPS)
    np.testing.assert_allclose(result * TOTAL, TOTAL[:, None] * result, atol=EPS)
    return result


def paired_controller(pair, sink, source):
    """Keep the preparation and independently record the reserve and sink."""
    eye = np.eye(9)
    tagged = pair.ravel()
    projector = np.outer(tagged, tagged.conj())
    if sink == "parked":
        projector = np.zeros_like(projector)
    if sink == "fixed":
        projector = eye
    # The 01 and 10 substates of reserve/sink have the same one-rung energy.
    swap = np.eye(4)[:, [0, 2, 1, 3]]
    gate = np.kron(eye - projector, np.eye(4)) + np.kron(projector, swap)
    energy = np.add.outer(RUNGS, [0, 1, 1, 2]).ravel()
    np.testing.assert_allclose(gate.conj().T @ gate, np.eye(36), atol=EPS)
    np.testing.assert_allclose(gate * energy, energy[:, None] * gate, atol=EPS)
    loaded = np.zeros((9, 4, source.shape[-1]), dtype=complex)
    loaded[:, 2] = source
    after = (gate @ loaded.reshape(36, -1)).reshape(loaded.shape)
    density = after.reshape(9, -1)
    # The kept or copied sources are fixed under the unread controller.
    np.testing.assert_allclose(
        density @ density.conj().T, source @ source.conj().T, atol=EPS
    )
    np.testing.assert_allclose(after[:, [0, 3]], 0, atol=EPS)
    return after[:, [2, 1]]


def cooling_channels():
    cooling = hold.cooldown_paths(hold.TAPS)
    rows = []
    for left, right in product(range(3), repeat=2):
        law = defaultdict(float)
        for (a, sign_a, stores_a), p in cooling[left].items():
            for (b, sign_b, stores_b), q in cooling[right].items():
                gained = sum(stores_a) + sum(stores_b)
                remainder = a + b
                assert gained + remainder == left + right
                law[gained, remainder, sum(sign_a) + sum(sign_b)] += p * q
        assert sum(law.values()) == 1
        rows.append(law)
    return rows


def work_reading(turn, before, cooling):
    source = np.zeros((9, LEVELS, 2, before.shape[-1]), dtype=complex)
    source[:, BATTERY_START] = before
    original = source.reshape(9 * LEVELS, -1)
    driver = lift(turn)
    # Reserve and sink labels do not couple to either material turn.
    advanced = (driver @ original).reshape(source.shape)
    np.testing.assert_allclose(
        driver.conj().T @ advanced.reshape(original.shape), original, atol=EPS
    )
    p = np.sum(abs(advanced) ** 2, axis=-1)
    matter = p.sum(axis=(1, 2))
    law = defaultdict(float)
    for matter_line, battery_read, sink_read in np.argwhere(p > 1e-20):
        prob = p[matter_line, battery_read, sink_read]
        assert RUNGS[matter_line] + battery_read == 1 + BATTERY_START
        debit = BATTERY_START - battery_read
        for (gain, left, signs), weight in cooling[matter_line].items():
            assert debit == gain + left - 1
            law[debit, int(sink_read), gain, left, signs, *divmod(matter_line, 3)] += (
                prob * weight
            )
    keys = sorted(law)
    table = np.array(keys)
    chances = np.array([law[key] for key in keys])
    np.testing.assert_allclose(chances.sum(), 1, atol=EPS)
    return matter, table, chances


def station(rng, enrollment, table, law, matter, gap, switch):
    held = counts(rng, enrollment, STARTS)
    n = int(held[5:].sum())
    tally = counts(rng, law, n)
    assert held[:5].sum() + tally.sum() == STARTS
    debit, sink, received, remain, signs, left, right = table.T
    # Complete observable ledger on every resolved path.
    np.testing.assert_array_equal(debit, received + remain - 1)
    ledger = tally @ table[:, :5] / n
    # Independent, bare-tape matter read on additional accepted preparations.
    bare_tally = counts(rng, matter, n)
    metered_tally = np.bincount(left * 3 + right, weights=tally, minlength=9)
    np.testing.assert_allclose(
        bare_tally / n, metered_tally / n, atol=2 * radius(n), rtol=0
    )
    return {
        "original_stops_and_received_prefixes": held.tolist(),
        "joint_terminal_work": tally.tolist(),
        "independent_bare_matter_reads": bare_tally.tolist(),
        "observed_ledger": ledger.tolist(),
        "work_recovering_cold_signs": float(ledger[0] * gap + ledger[1] * switch),
        "work_dumping_cold_signs": float(
            ledger[0] * gap + (ledger[1] + ledger[4]) * switch
        ),
    }


def corners(left, right):
    values = [x * y for x, y in product(left, right)]
    return min(values), max(values)


def work_contrast(one, other, clocks):
    reading = np.asarray(one["observed_ledger"]) - np.asarray(other["observed_ledger"])
    error = sum(
        radius(sum(r["original_stops_and_received_prefixes"][5:])) for r in (one, other)
    )
    matter = corners(
        reading[0] + np.array([-4, 4]) * error, clocks["matter"]["interval"]
    )
    results = {}
    for reset, cold in (("recover", 0), ("dump", 1)):
        point = reading[1] + cold * reading[4]
        resolution = (1 + cold * 8) * error
        switch = corners(
            point + np.array([-resolution, resolution]), clocks["switch"]["interval"]
        )
        results[reset] = [float(a + b) for a, b in zip(matter, switch, strict=True)]
    return results


def summary(arms, clocks):
    outcomes = {}
    for label in ("parked", "fixed", "paired"):
        near = arms[f"{label}_coherent"]["stations"]
        far = arms[f"{label}_copied"]["stations"]
        comparisons = [
            work_contrast(a, b, c) for a, b, c in zip(near, far, clocks, strict=True)
        ]
        expected = link.reset.GAP / 2 if label == "paired" else 0
        for band in comparisons:
            for limits in band.values():
                assert limits[0] <= expected <= limits[1]
                if label == "paired":
                    assert min(limits) > 0
        outcomes[label] = comparisons
    return outcomes


def panel(pair, left, right, enrollment, cooling, gap, index, clocks):
    turn = np.kron(left, right)
    np.testing.assert_allclose(
        lift(np.kron(left, np.eye(3))) @ lift(np.kron(np.eye(3), right)),
        lift(turn),
        atol=EPS,
    )
    copies = pair * np.eye(3)[None, :, :]
    opposite = pair.copy()
    opposite[0] *= -1
    arms = {}
    for j, (name, prep, sink) in enumerate(
        (
            ("parked_coherent", pair, "parked"),
            ("parked_copied", copies, "parked"),
            ("fixed_coherent", pair, "fixed"),
            ("fixed_copied", copies, "fixed"),
            ("paired_coherent", pair, "paired"),
            ("paired_copied", copies, "paired"),
            ("paired_phase_reversed", opposite, "paired"),
        )
    ):
        material = prep.reshape(9, -1)
        bare = np.sum(abs(turn @ material) ** 2, axis=-1)
        selected = paired_controller(pair, sink, material)
        matter, table, law = work_reading(turn, selected, cooling)
        np.testing.assert_allclose(matter, bare, atol=EPS)
        mean = law @ table
        exact_sink = (0, 0, 1, 1, 1, 0.5, 0)[j]
        np.testing.assert_allclose(mean[1], exact_sink, atol=EPS)
        if arms:
            common = np.array(arms["parked_coherent"]["exact_ledger"])
            np.testing.assert_allclose(
                mean[[0, 2, 3, 4]], common[[0, 2, 3, 4]], atol=EPS
            )
        observers = [
            station(
                np.random.default_rng([seed, index, j]),
                enrollment,
                table,
                law,
                bare,
                gap,
                link.reset.GAP,
            )
            for seed in SEEDS
        ]
        arms[name] = {
            "terminal_labels": table.tolist(),
            "exact_ledger": mean.tolist(),
            "stations": observers,
        }
    return {
        "preparations": arms,
        "coherent_minus_copy_intervals": summary(arms, clocks),
    }


def acquire():
    source, settings, frames, _, _ = link.route.booking_records()
    dial, gap, gateway, meter, preparation = link.clock_and_bookings(source, settings)
    _, _, admission = link.enrolled_link(preparation)
    ray = link.booking(np.outer(link.I3[0], link.I3[1]), (0, 1), -1, preparation[-1])
    pair = ray[..., None] / np.sqrt(admission)
    np.testing.assert_allclose(
        np.sum(abs(pair) ** 2 * (RUNGS != 1).reshape(3, 3, 1)), 0, atol=EPS
    )
    transport.verify_herald(pair, gateway, meter)
    _, home, near, far, start, move_book = ranged.enrolled_graph(source)
    ranged.certify_move((near[1], far[1]))
    excerpt = link.route.archive.RECEIPT
    data = json.loads(gzip.decompress(excerpt.read_bytes()))
    by_owner = {int(row["owner"]): row for row in data["excerpts"]}
    cooling = cooling_channels()
    clocks = [
        {
            "matter": link.reset.clock(np.random.default_rng([seed, 901]), gap),
            "switch": link.reset.clock(
                np.random.default_rng([seed, 902]), link.reset.GAP
            ),
        }
        for seed in SEEDS
    ]
    placements = {}
    for i, (label, site) in enumerate((("near", near), ("far", far))):
        first, first_tape = hold.endpoint_turns(by_owner[site[0]], site[1], dial, start)
        second, second_tape = hold.endpoint_turns(
            by_owner[home[0]], home[1], dial, start
        )
        approach = 1 if label == "near" else 1 - 0.5**ranged.CAP
        enroll = hold.prefix(source, settings, frames, dial, approach)
        holds = {
            str(wait): panel(
                pair,
                first[wait],
                second[wait],
                enroll,
                cooling,
                gap,
                10 * i + j,
                clocks,
            )
            for j, wait in enumerate(WAITS)
        }
        placements[label] = {
            "endpoints": [site, home],
            "keyed_half_return_ticks": i + 2,
            "booking_tapes_sha256": {
                name: sha256(json.dumps(tape).encode()).hexdigest()
                for name, tape in (("center", first_tape), ("source", second_tape))
            },
            "separate_centre_read": hold.centre_check(pair, first[128], second[128]),
            "held_work": holds,
        }
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "archived_source_sha256": digest(excerpt),
        "held_work_source_sha256": digest(hold.RECEIPT),
        "keyed_range_source_sha256": digest(ranged.RECEIPT),
        "placement_sweep": start,
        "placement_booking": move_book,
        "original_starts_per_setting_and_station": STARTS,
        "station_seeds": SEEDS,
        "clocks": clocks,
        "terminal_column_order": [
            "matter_battery_debit",
            "sink_rung",
            "cold_stores",
            "remaining_material",
            "cold_sign_debits",
            "left_held_rungs",
            "right_held_rungs",
        ],
        "placements": placements,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    data = acquire()
    text = json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n"
    if opts.write:
        RECEIPT.write_text(text)
    elif RECEIPT.read_text() != text:
        raise ValueError("Held-drive comparison differs from its receipt")
    print("Both placements passed the metered hold, cold and controller checks.")


if __name__ == "__main__":
    main()
