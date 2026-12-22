"""Test the actual held word against independently compared local phase references."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..local_centre_witness import __main__ as previous

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
WORK = previous.WORK
LINK, HOLD, RANGED = WORK.link, WORK.hold, WORK.ranged
OMEGA = previous.prior.OMEGA
TOL = 4e-11
SEEDS = (224103, 224107)
BENCHES = (("sensing", "protected"), ("sensing", "bypass"), ("protected", "bypass"))
SHAPE = previous.SHAPE


def posted_words(row, port, dial, start):
    """Replay the marked and clear sectors on the same ordered archive turns."""
    recorded, events = HOLD.endpoint_turns(row, port, dial, start)
    marked, clear = np.eye(3), np.eye(3)
    marked_prefix, clear_prefix = {0: marked}, {0: clear}
    addresses = LINK.route.archive.law.LABELLING
    word_hashes = {0: sha256(b"").hexdigest()}
    checksum = sha256()
    for i, (sweep, bank, mask) in enumerate(events):
        address = addresses[bank] if bank < 30 else row["gateways"][bank - 30][1]
        wide = LINK.face.sim.rotation(*address, mask.bit_count())
        np.testing.assert_allclose(wide.imag, 0, atol=TOL)
        np.testing.assert_allclose(wide[:3, 3:], 0, atol=TOL)
        np.testing.assert_allclose(wide[3:, :3], 0, atol=TOL)
        marked = wide[3:, 3:].real @ marked
        clear = wide[:3, :3].real @ clear
        checksum.update(f"{sweep}/{bank}/{mask}\n".encode("ascii"))
        if i == len(events) - 1 or events[i + 1][0] != sweep:
            wait = sweep - start
            if wait in WORK.WAITS:
                actual = dial.conj().T @ marked @ dial
                np.testing.assert_allclose(actual, recorded[wait], atol=TOL)
                marked_prefix[wait] = actual
                clear_prefix[wait] = dial.conj().T @ clear @ dial
                word_hashes[wait] = checksum.hexdigest()
    return marked_prefix, clear_prefix, word_hashes


def detector(rails):
    response = {}
    for left, right in BENCHES:
        a, b = rails[left], rails[right]
        law = (
            abs(np.array([[(b + s * q * a) / 2 for s in (1, -1)] for q in (1, -1j)]))
            ** 2
        )
        np.testing.assert_allclose(law.reshape(2, -1).sum(axis=1), 1, atol=TOL)
        response[f"{left}/{right}"] = law
    return response


def signals(pair, marked, clear, home):
    start = np.zeros(SHAPE, dtype=complex)
    start[:, WORK.READY, :, WORK.READY] = pair[:, :, 0]
    home_turn = WORK.lift(home)

    def drive(turn):
        return (np.kron(WORK.lift(turn), home_turn) @ start.ravel()).reshape(SHAPE)

    marked_repeated = np.linalg.matrix_power(marked, 3)
    clear_repeated = np.linalg.matrix_power(clear, 3)
    idle, live, blank = [drive(u) for u in (np.eye(3), marked, clear)]
    three_live, three_blank = [drive(u) for u in (marked_repeated, clear_repeated)]
    modes = {
        "marked": (live, live, idle),
        "marked_threefold": (three_live, three_live, idle),
        "clear": (blank, blank, idle),
        "clear_threefold": (three_blank, three_blank, idle),
        "installed_plus": (OMEGA * live, live, idle),
        "installed_minus": (OMEGA.conjugate() * live, live, idle),
        "single_reference_spoof": (live, OMEGA.conjugate() * live, idle),
        "both_references_spoof": (
            live,
            OMEGA.conjugate() * live,
            OMEGA.conjugate() * idle,
        ),
        "shared_route_phase": (OMEGA * live, OMEGA * live, OMEGA * idle),
    }
    readings = {
        name: detector(
            dict(zip(("sensing", "protected", "bypass"), rails, strict=True))
        )
        for name, rails in modes.items()
    }
    for bench in readings["marked"]:
        np.testing.assert_allclose(
            readings["marked"][bench], readings["shared_route_phase"][bench], atol=TOL
        )
        np.testing.assert_allclose(
            readings["installed_plus"][bench],
            readings["both_references_spoof"][bench],
            atol=TOL,
        )
        for name in (
            "installed_plus",
            "installed_minus",
            "single_reference_spoof",
            "both_references_spoof",
        ):
            np.testing.assert_allclose(
                readings[name][bench].sum(axis=1),
                readings["marked"][bench].sum(axis=1),
                atol=TOL,
            )
    np.testing.assert_allclose(
        readings["installed_plus"]["sensing/protected"],
        readings["single_reference_spoof"]["sensing/protected"],
        atol=TOL,
    )
    middles = {
        name: turn[1, 1]
        for name, turn in (
            ("marked", marked),
            ("clear", clear),
            ("marked_threefold", marked_repeated),
            ("clear_threefold", clear_repeated),
        )
    }
    for name, c in middles.items():
        np.testing.assert_allclose(c.imag, 0, atol=TOL)
        x, y = readings[name]["sensing/bypass"][:, :, 1, WORK.READY].sum(axis=(2, 3))
        np.testing.assert_allclose(
            [2 * (x[0] - x[1]), 2 * (y[0] - y[1])], [c.real, 0], atol=TOL
        )
    return readings, {
        "middle_return_real": {k: float(z.real) for k, z in middles.items()},
        "marked_mean_square_threefold_miss": float(
            np.linalg.norm((marked_repeated - np.eye(3))[:, :2]) ** 2 / 2
        ),
    }


def acquire(rng, law, enrollment, bins):
    started = counts(rng, enrollment, WORK.STARTS)
    n = int(started[5:].sum())
    recorded = np.array([counts(rng, p, n) for p in law])
    np.testing.assert_allclose(recorded / n, law, atol=radius(n), rtol=0)
    selected = recorded.reshape(2, 2, -1)[..., bins]
    np.testing.assert_array_equal(selected.sum(axis=(1, 2)), n)
    return {
        "commissioning_counts": started.tolist(),
        "accepted": n,
        "counts": selected.tolist(),
    }


def panel(pair, marked, clear, home, enroll, seed_code):
    readings, exact = signals(pair, marked, clear, home)
    all_laws = [p for benches in readings.values() for p in benches.values()]
    bins = np.flatnonzero(np.sum(all_laws, axis=(0, 1, 2)).ravel() > 1e-18)
    addresses = np.array(np.unravel_index(bins, SHAPE)).T
    for m, a, n, b in addresses:
        assert (m - (WORK.READY - a), n - (WORK.READY - b)) in WORK.BRANCHES
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, seed_code])
        stations.append(
            {
                name: {
                    bench: acquire(rng, law, enroll, bins)
                    for bench, law in benches.items()
                }
                for name, benches in readings.items()
            }
        )
    return {
        "work_bin_addresses": addresses.tolist(),
        "predicted": exact,
        "stations": stations,
    }


def run():
    source, settings, frames, _, _ = LINK.route.booking_records()
    dial, gap, gateway, meter, prep = LINK.clock_and_bookings(source, settings)
    np.testing.assert_allclose(dial[:, 1].imag, 0, atol=TOL)
    _, _, admission = LINK.enrolled_link(prep)
    ray = LINK.booking(np.outer(LINK.I3[0], LINK.I3[1]), (0, 1), -1, prep[-1])
    pair = ray[..., None] / np.sqrt(admission)
    WORK.transport.verify_herald(pair, gateway, meter)
    _, home, near, far, start, booking = RANGED.enrolled_graph(source)
    RANGED.certify_move((near[1], far[1]))
    archive = LINK.route.archive.RECEIPT
    owners = {
        int(row["owner"]): row
        for row in json.loads(gzip.decompress(archive.read_bytes()))["excerpts"]
    }
    home_turns, _ = HOLD.endpoint_turns(owners[home[0]], home[1], dial, start)
    placements = {}
    for i, site in enumerate((near, far)):
        marked, clear, hashes = posted_words(owners[site[0]], site[1], dial, start)
        enroll = HOLD.prefix(
            source, settings, frames, dial, 1 if i == 0 else 1 - 0.5**RANGED.CAP
        )
        placements[str(i + 2)] = {
            "endpoints": [site, home],
            "holds": {
                str(wait): {
                    "ordered_word_sha256": hashes[wait],
                    **panel(
                        pair,
                        marked[wait],
                        clear[wait],
                        home_turns[wait],
                        enroll,
                        1000 * i + wait,
                    ),
                }
                for wait in WORK.WAITS
            },
        }
    clocks = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, 33])
        clocks.append(
            {
                "each_battery_period": [LINK.reset.clock(rng, gap) for _ in range(2)],
                "third_bypass_phase": LINK.reset.clock(rng, 0),
                "cubic_plate": LINK.reset.clock(rng, 2 * np.pi / 3),
            }
        )
    return {
        "protocol_sha256": digest(HERE / "DESIGN.md"),
        "archive_sha256": digest(archive),
        "prior_local_read_sha256": digest(previous.RECEIPT),
        "held_start_sweep": start,
        "booking": booking,
        "calibrated_middle_reference_real": dial[:, 1].real.tolist(),
        "enrollment_starts": WORK.STARTS,
        "station_seeds": SEEDS,
        "battery_ready": WORK.READY,
        "count_axes": ["quadrature", "lamp", "work_bin"],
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
        raise SystemExit("Protected centre records differ from their saved receipt")
    print(
        "Verified two independently compared references and the native cyclic candidate."
    )


if __name__ == "__main__":
    main()
