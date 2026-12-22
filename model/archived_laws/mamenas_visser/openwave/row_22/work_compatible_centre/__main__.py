"""Compare complementary held copies with complete independent sharp work."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..protected_native_centre import __main__ as source

HERE = Path(__file__).resolve().parent
OUT = HERE / "records.json.gz"
WORK, LINK, HOLD, RANGED = source.WORK, source.LINK, source.HOLD, source.RANGED
OMEGA, TOL = source.OMEGA, source.TOL
STARTS = 2**49
SEEDS = (226007, 226013)
INPUTS = np.array([[0, 1, 1, 0], [1, 0, 0, 1]])
RUNGS = np.array(list(product(range(3), repeat=4)))
ANALYZERS = (1, -1j, OMEGA.conjugate(), OMEGA)


def all_words(row, port, dial, start):
    _, events = HOLD.endpoint_turns(row, port, dial, start)
    marked, clear = np.eye(3), np.eye(3)
    words = {0: (marked, clear, sha256(b"").hexdigest())}
    keys = LINK.route.archive.law.LABELLING
    tape = sha256()
    for i, (at, idx, mask) in enumerate(events):
        seam = keys[idx] if idx < 30 else row["gateways"][idx - 30][1]
        wide = LINK.face.sim.rotation(*seam, mask.bit_count())
        marked = wide[3:, 3:] @ marked
        clear = wide[:3, :3] @ clear
        tape.update(f"{at}/{idx}/{mask}\n".encode("ascii"))
        if i + 1 == len(events) or events[i + 1][0] != at:
            words[at - start] = (
                dial.conj().T @ marked @ dial,
                dial.conj().T @ clear @ dial,
                tape.hexdigest(),
            )
    assert set(words) == set(range(513))
    return words


def select(moved, home):
    scan = []
    for wait in range(1, 513):
        u, v = moved[wait][0], home[wait][0]
        amplitude = np.prod(np.r_[u.diagonal()[:2], v.diagonal()[:2]])
        weight = float(abs(amplitude) ** 2)
        if weight < 0.01:
            continue
        phase = amplitude / amplitude.conjugate()
        chord, order = min((abs(phase - OMEGA**s), s) for s in (-1, 1))
        scan.append((float(chord), wait, order, float(np.angle(phase)), weight))
    return min(scan), len(scan)


def rails(turns):
    return (*turns, *turns)


def verify_lift(turn):
    ready = WORK.READY
    recorded = WORK.lift(turn).reshape(3, WORK.LEVELS, 3, WORK.LEVELS)
    expected = np.zeros((3, WORK.LEVELS, 3), dtype=complex)
    for m, i in product(range(3), repeat=2):
        expected[m, ready + i - m, i] = turn[m, i]
    np.testing.assert_allclose(recorded[..., ready], expected, atol=TOL)


def finished(turns):
    operators = rails(turns)
    return np.array(
        [
            np.prod(
                [
                    t[RUNGS[:, q], i]
                    for q, (t, i) in enumerate(zip(operators, initial, strict=True))
                ],
                axis=0,
            )
            / np.sqrt(2)
            for initial in INPUTS
        ]
    )


def middle(first, second):
    """Return amplitudes by logical limb, intermediate rung word and terminal word."""
    before, after = rails(first), rails(second)
    return np.array(
        [
            np.prod(
                [
                    b[RUNGS[:, k][None, :], RUNGS[:, k][:, None]]
                    * a[RUNGS[:, k], i][:, None]
                    for k, (a, b, i) in enumerate(
                        zip(before, after, initial, strict=True)
                    )
                ],
                axis=0,
            )
            / np.sqrt(2)
            for initial in INPUTS
        ]
    )


def lamps(sensing, reference, analyzers):
    table = (
        abs(
            np.array(
                [
                    [(reference + s * q * sensing) / 2 for s in (1, -1)]
                    for q in analyzers
                ]
            )
        )
        ** 2
    )
    np.testing.assert_allclose(
        table.reshape(len(analyzers), -1).sum(axis=1), 1, atol=TOL
    )
    return table


def commission(rng, enroll):
    fills = [counts(rng, enroll, STARTS) for _ in range(2)]
    slots = [int(f[5:].sum()) for f in fills]
    joined = min(slots)
    accepted = int(rng.binomial(joined, 0.5))
    return {
        "commissioning_counts": [f.tolist() for f in fills],
        "unused_enrolled_slots": [n - joined for n in slots],
        "discarded_total_rung_checks": joined - accepted,
        "accepted": accepted,
    }


def bank(rng, table, enroll):
    booked = commission(rng, enroll)
    n = booked["accepted"]
    tally = np.array([counts(rng, law, n) for law in table])
    np.testing.assert_allclose(tally / n, table, atol=radius(n), rtol=0)
    return {**booked, "counts": tally.tolist()}


def adjoints(turns):
    return tuple(t.conj().T for t in turns)


def panel(moved, home, choice, enroll, code):
    distance, wait, root, phase, ready = choice
    early = wait // 2
    turns = moved[wait][0], home[wait][0]
    clear = moved[wait][1], home[wait][1]
    first = moved[early][0], home[early][0]
    second = tuple(u @ a.conj().T for u, a in zip(turns, first, strict=True))
    for turn in (*turns, *first, *second, *clear):
        verify_lift(turn)
    for total, prefix, suffix in zip(turns, first, second, strict=True):
        np.testing.assert_allclose(
            WORK.lift(suffix) @ WORK.lift(prefix), WORK.lift(total), atol=TOL
        )
    forward, reversed_ = finished(turns), finished(adjoints(turns))
    rebooked = finished(tuple(a @ b for a, b in zip(first, second, strict=True)))
    mirror_clear, reverse_clear = finished(clear), finished(adjoints(clear))
    doubled = np.array([np.flatnonzero(np.all(RUNGS == i, axis=1))[0] for i in INPUTS])
    joined = np.arange(2)
    np.testing.assert_allclose(
        forward[joined, doubled], forward[joined, doubled][0], atol=TOL
    )
    np.testing.assert_allclose(
        forward[joined, doubled],
        np.exp(1j * phase) * reversed_[joined, doubled],
        atol=TOL,
    )
    np.testing.assert_allclose(abs(forward[joined, doubled]) ** 2, ready / 2, atol=TOL)
    active_paths = middle(first, second)
    reverse_paths = middle(adjoints(second), adjoints(first))
    np.testing.assert_allclose(active_paths.sum(axis=1), forward, atol=TOL)
    np.testing.assert_allclose(reverse_paths.sum(axis=1), reversed_, atol=TOL)
    a = np.array([active_paths[i, :, j] for i, j in enumerate(doubled)])
    b = np.array([reverse_paths[i, :, j] for i, j in enumerate(doubled)])
    np.testing.assert_allclose(a, b.conjugate(), atol=TOL)
    weights = np.sum(abs(a) ** 2, axis=1)
    vis = np.sum(a * b.conjugate(), axis=1) / weights
    np.testing.assert_allclose(vis, vis[0], atol=TOL)
    assert abs(vis[0]) < 0.999
    arms = {
        "marked_forward_adjoint": lamps(forward, reversed_, ANALYZERS),
        "protected_forward_adjoint": lamps(forward.copy(), reversed_, ANALYZERS),
        "forward_protected": lamps(forward, forward.copy(), ANALYZERS),
        "forward_half_order_swap": lamps(forward, rebooked, ANALYZERS),
        "clear_forward_adjoint": lamps(mirror_clear, reverse_clear, ANALYZERS),
        "installed_cubic": lamps(OMEGA**root * reversed_, reversed_, ANALYZERS),
    }
    copied = lamps(active_paths, reverse_paths, (1, -1j))
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, code, wait])
        stations.append(
            {
                "root_reference_clock": LINK.reset.clock(rng, root * 2 * np.pi / 3),
                "native_ready_phase_clock": LINK.reset.clock(rng, phase),
                "complete_final": {
                    name: bank(rng, law, enroll) for name, law in arms.items()
                },
                "midpoint_work_copied": bank(rng, copied, enroll),
            }
        )
    return {
        "wait": wait,
        "split": early,
        "root_sign": root,
        "target_chord": distance,
        "predicted_common_phase": phase,
        "final_all_zero_meter_probability": ready,
        "copied_read_prediction": [float(vis[0].real), float(vis[0].imag)],
        "work_ready_outputs": doubled.tolist(),
        "word_sha256": [moved[wait][2], home[wait][2]],
        "midpoint_sha256": [moved[early][2], home[early][2]],
        "stations": stations,
    }


def run():
    context, settings, frames, _, _ = LINK.route.booking_records()
    dial, _, gateway, meter, prep = LINK.clock_and_bookings(context, settings)
    _, _, admission = LINK.enrolled_link(prep)
    base = LINK.booking(
        np.outer(LINK.I3[0], LINK.I3[1]), (0, 1), -1, prep[-1]
    ) / np.sqrt(admission)
    WORK.transport.verify_herald(base[..., None], gateway, meter)
    phase = base[0, 1] * base[1, 0]
    np.testing.assert_allclose(abs(phase) ** 2, 0.25, atol=TOL)
    _, home, near, far, start, booking = RANGED.enrolled_graph(context)
    RANGED.certify_move((near[1], far[1]))
    archive = LINK.route.archive.RECEIPT
    owners = {
        int(row["owner"]): row
        for row in json.loads(gzip.decompress(archive.read_bytes()))["excerpts"]
    }
    hu = all_words(owners[home[0]], home[1], dial, start)
    placements = {}
    for i, site in enumerate((near, far)):
        mu = all_words(owners[site[0]], site[1], dial, start)
        choice, passed = select(mu, hu)
        enroll = HOLD.prefix(
            context, settings, frames, dial, 1 if i == 0 else 1 - 0.5**RANGED.CAP
        )
        placements[str(i + 2)] = {
            "endpoints": [site, home],
            "eligible_scanned_stops": passed,
            **panel(mu, hu, choice, enroll, i),
        }
    return {
        "protocol_sha256": digest(HERE / "DESIGN.md"),
        "archive_sha256": digest(archive),
        "previous_sharp_work_sha256": digest(source.RECEIPT),
        "start_sweep": start,
        "booking": booking,
        "starts_per_fill": STARTS,
        "seeds": SEEDS,
        "input_words": INPUTS.tolist(),
        "ordered_rung_words": RUNGS.tolist(),
        "locations": ["moved_copy_1", "home_copy_1", "moved_copy_2", "home_copy_2"],
        "final_meter_count_axes": [
            "quadrature",
            "lamp",
            "logical_limb",
            "terminal_rung_word",
        ],
        "copied_count_axes": [
            "quadrature",
            "lamp",
            "logical_limb",
            "midpoint_rung_word",
            "terminal_rung_word",
        ],
        "placements": placements,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    payload = (
        json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        OUT.write_bytes(gzip.compress(payload, compresslevel=9, mtime=0))
    elif gzip.decompress(OUT.read_bytes()) != payload:
        raise SystemExit(
            "Work-compatible echo differed from the retained detector counts"
        )
    print("Verified the two-copy common echo, ordered controls and full sharp work.")


if __name__ == "__main__":
    main()
