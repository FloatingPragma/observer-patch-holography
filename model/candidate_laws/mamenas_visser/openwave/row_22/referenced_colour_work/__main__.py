"""Read a referenced cubic phase on the separately metered transported pair."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..resolved_work_history import __main__ as work

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
CAL_STARTS = 2**20
SEEDS = (222101, 222107)
TOL = work.TOL
LADDER = work.LEVELS
READY = work.READY
OMEGA = work.PI3
F3 = OMEGA ** (-np.outer(np.arange(3), np.arange(3)))


def ternary(arms):
    """Equal-amplitude source and three-port Fourier comparator."""
    output = np.einsum("pk,kmanc->pmanc", F3, arms) / 3
    law = abs(output) ** 2
    np.testing.assert_allclose(law.sum(), 1, atol=TOL)
    return law


def moved_reference(turns):
    """Calibrate each independent sharp input and output transition."""
    inputs = np.arange(3) * LADDER + READY
    lifted = np.array([work.lift(turn) for turn in turns])
    return lifted[:, :, inputs].reshape(3, 3, LADDER, 3)


def registered_transitions(references):
    """Read the allowed transition for each sharp meter record."""
    posted = {}
    for k, final, battery in product(range(3), range(3), range(LADDER)):
        initial = final - (READY - battery)
        if initial in range(3):
            posted[f"{k}/{initial}/{final}/{battery}"] = references[
                k, final, battery, initial
            ]
    return posted


def calibrate(rng, posted):
    """Ramsey comparisons for each allowed transition against its own bypass."""
    stations = {}
    for label, amplitude in posted.items():
        # The bypass has unit amplitude. A failed terminal-rung or debit
        # check remains in the denominator on both quadratures.
        one = (1 + abs(amplitude) ** 2) / 2
        signs = np.array([amplitude.real, amplitude.imag])
        law = np.array([np.full(2, 1 - one), (one + signs) / 2, (one - signs) / 2]).T
        retained = np.array([counts(rng, row, CAL_STARTS) for row in law])
        error = radius(CAL_STARTS, width=2)
        np.testing.assert_allclose(
            (retained[:, 1] - retained[:, 2]) / CAL_STARTS,
            law[:, 1] - law[:, 2],
            atol=error,
        )
        stations[label] = retained.tolist()
    return stations


def arm_reads(moved, home, pair):
    turns = np.array([np.eye(3), moved, moved @ moved])
    references = moved_reference(turns)
    base = np.zeros((3, LADDER, 3, LADDER), dtype=complex)
    base[:, READY, :, READY] = pair[:, :, 0]
    end = work.lift(home)
    driven, phase_on_material = [], {k: [] for k in (-1, 1)}
    for k, turn in enumerate(turns):
        joint = np.kron(work.lift(turn), end)
        driven.append((joint @ base.ravel()).reshape(base.shape))
        for sign, rows in phase_on_material.items():
            scalar = np.eye(3) * OMEGA ** (k * sign)
            controlled_material = np.einsum("ij,japb->iapb", scalar, base)
            rows.append((joint @ controlled_material.ravel()).reshape(base.shape))
    driven = np.asarray(driven)
    fix = np.ones((3, 3, LADDER), dtype=complex)
    for final, battery in product(range(3), range(LADDER)):
        initial = final - (READY - battery)
        if initial in range(3):
            phase = references[:, final, battery, initial]
            fix[:, final, battery] = np.exp(-1j * np.angle(phase))
    fix = fix[..., None, None]
    matched = driven * fix
    raw = ternary(driven)
    native = ternary(matched)
    # In every occupied joint bin, all three matched arm entries share
    # the same home and preparation factor, up to real nonnegative weights.
    np.testing.assert_allclose(native[1], native[2], atol=TOL, rtol=0)
    assert native[0].sum() > native[1].sum() + 0.05
    laws = {"native_unmatched": raw, "native_matched": native}
    for sign, name in ((1, "plus"), (-1, "minus")):
        routing_factor = OMEGA ** (sign * np.arange(3))
        material = ternary(np.asarray(phase_on_material[sign]) * fix)
        routing = ternary(matched * routing_factor[:, None, None, None, None])
        np.testing.assert_allclose(material, routing, atol=TOL, rtol=0)
        np.testing.assert_allclose(material, np.roll(native, sign, axis=0), atol=TOL)
        laws[f"installed_material_{name}"] = material
        laws[f"matched_routing_tag_{name}"] = routing
        equal_turn = np.repeat(driven[1:2], 3, axis=0)
        laws[f"equal_turn_calibration_{name}"] = ternary(
            equal_turn * routing_factor[:, None, None, None, None]
        )
        np.testing.assert_allclose(
            laws[f"equal_turn_calibration_{name}"].sum(axis=(1, 2, 3, 4)),
            np.eye(3)[sign % 3],
            atol=TOL,
        )
    for name, law in laws.items():
        if not name.startswith("equal_turn_calibration"):
            np.testing.assert_allclose(law.sum(axis=0), native.sum(axis=0), atol=TOL)
        for m, a, n, b in np.argwhere(law.sum(axis=0) > 1e-18):
            assert (m - (READY - a), n - (READY - b)) in work.BRANCHES
    return references, laws


def retain(rng, law, enrollment, addresses):
    admitted = counts(rng, enrollment, work.STARTS)
    accepted = int(admitted[5:].sum())
    tally = counts(rng, law, accepted)
    np.testing.assert_allclose(tally / accepted, law, atol=radius(accepted), rtol=0)
    return {
        "commissioning_counts": admitted.tolist(),
        "accepted": accepted,
        "joined_counts": tally[
            :, addresses[:, 0], addresses[:, 1], addresses[:, 2], addresses[:, 3]
        ].T.tolist(),
    }


def panel(left, right, pair, enroll, seed_code):
    references, laws = arm_reads(left, right, pair)
    posted = registered_transitions(references)
    addresses = np.argwhere(np.sum(list(laws.values()), axis=(0, 1)) > 1e-18)
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, seed_code])
        phase = calibrate(rng, posted)
        records = {
            name: retain(rng, law, enroll, addresses) for name, law in laws.items()
        }
        stations.append({"local_transition_calibration": phase, "compared": records})
    return {
        "work_bin_addresses": addresses.tolist(),
        "posted_transition_reference": {
            label: [z.real, z.imag] for label, z in posted.items()
        },
        "port_laws": {
            name: [round(float(v), 12) for v in law.sum(axis=(1, 2, 3, 4))]
            for name, law in laws.items()
        },
        "stations": stations,
    }


def run():
    link, hold, ranged = work.link, work.hold, work.ranged
    source, settings, frames, _, _ = link.route.booking_records()
    dial, gap, gateway, meter, preparation = link.clock_and_bookings(source, settings)
    _, _, admission = link.enrolled_link(preparation)
    ray = link.booking(np.outer(link.I3[0], link.I3[1]), (0, 1), -1, preparation[-1])
    pair = ray[..., None] / np.sqrt(admission)
    work.transport.verify_herald(pair, gateway, meter)
    _, home, near, far, start, move_book = ranged.enrolled_graph(source)
    ranged.certify_move((near[1], far[1]))
    archive = link.route.archive.RECEIPT
    owners = {
        int(row["owner"]): row
        for row in json.loads(gzip.decompress(archive.read_bytes()))["excerpts"]
    }
    home_turns, _ = hold.endpoint_turns(owners[home[0]], home[1], dial, start)
    placements = {}
    for i, (name, site) in enumerate((("near", near), ("far", far))):
        turns, _ = hold.endpoint_turns(owners[site[0]], site[1], dial, start)
        enroll = hold.prefix(
            source, settings, frames, dial, 1 if i == 0 else 1 - 0.5**ranged.CAP
        )
        placements[name] = {
            "offers": i + 2,
            "endpoints": [site, home],
            "holds": {
                str(wait): panel(
                    turns[wait], home_turns[wait], pair, enroll, 1000 * i + wait
                )
                for wait in work.WAITS
            },
        }
    clocks = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, 33])
        clocks.append(
            {
                "left_meter": link.reset.clock(rng, gap),
                "right_meter": link.reset.clock(rng, gap),
                "installed_positive": link.reset.clock(rng, 2 * np.pi / 3),
                "installed_negative": link.reset.clock(rng, -2 * np.pi / 3),
            }
        )
    return {
        "protocol_sha256": digest(HERE / "DESIGN.md"),
        "archive_sha256": digest(archive),
        "separate_work_source_sha256": digest(work.RECEIPT),
        "range_source_sha256": digest(ranged.RECEIPT),
        "booked_start_sweep": start,
        "placement_booking": move_book,
        "calibration_starts": CAL_STARTS,
        "enrollment_starts": work.STARTS,
        "station_seeds": SEEDS,
        "work_bin_axes": [
            "left_matter",
            "left_battery",
            "right_matter",
            "right_battery",
        ],
        "battery_ready_rung": READY,
        "clocks": clocks,
        "placements": placements,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    payload = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(payload)
    elif RECEIPT.read_text() != payload:
        raise SystemExit("Ternary work records differ from their stored receipt")
    print("Matched ternary ports pass at both separately metered placements.")


if __name__ == "__main__":
    main()
