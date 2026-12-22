"""Calibrate and meter a collective circular code on the actual held words."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..protected_native_centre import __main__ as source

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
SEEDS = (225109, 225111)
WORK, LINK, HOLD, RANGED = source.WORK, source.LINK, source.HOLD, source.RANGED
OMEGA, TOL = source.OMEGA, source.TOL
POWER_READS = (1, -1j, OMEGA.conjugate(), OMEGA)


def eigenframe(turn):
    values, axes = np.linalg.eig(turn)
    order = np.argsort(np.angle(values))[::-1]
    values, axes = values[order], axes[:, order]
    theta = float(np.angle(values[0]))
    np.testing.assert_allclose(
        values, np.exp(1j * np.array([theta, 0, -theta])), atol=TOL
    )
    np.testing.assert_allclose(axes @ axes.conj().T, np.eye(3), atol=TOL)
    return axes, theta


def matching_turn(axes, angle):
    return (axes * np.exp(1j * np.array([angle, 0, -angle]))) @ axes.conj().T


def pair_rotation(left, right, pair):
    return left @ pair @ right.T


def code_preparations(left, right, pair):
    moved_circle = np.outer(left[:, 0], right[:, 1])
    home_circle = np.outer(left[:, 1], right[:, 0])
    collective = pair_rotation(left, right, pair)
    assert abs(np.vdot(moved_circle, home_circle)) < TOL
    np.testing.assert_allclose(
        abs(np.vdot(moved_circle, collective)), 1 / np.sqrt(2), atol=TOL
    )
    np.testing.assert_allclose(
        abs(np.vdot(home_circle, collective)), 1 / np.sqrt(2), atol=TOL
    )
    return {
        "circle_at_moved": moved_circle,
        "circle_at_home": home_circle,
        "coherent_shared_circle": collective,
        "opposite_circle": pair_rotation(left[:, [2, 1, 0]], right[:, [2, 1, 0]], pair),
        "original_pair": pair,
    }


def direct_law(sensing, reference, analyzers):
    return (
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


def unmetered(arms):
    sensing, protected, parked = arms
    return {
        "sensing/bypass": direct_law(sensing, parked, POWER_READS)
        .reshape(4, 2, -1)
        .sum(axis=2),
        "protected/bypass": direct_law(protected, parked, POWER_READS)
        .reshape(4, 2, -1)
        .sum(axis=2),
        "sensing/protected": direct_law(sensing, protected, POWER_READS)
        .reshape(4, 2, -1)
        .sum(axis=2),
    }


def sharp_banks(pair, marked, clear, tuned):
    init = np.zeros(source.SHAPE, dtype=complex)
    init[:, WORK.READY, :, WORK.READY] = pair

    def drive(operators):
        left, right = [WORK.lift(pulse) for pulse in operators]
        return (np.kron(left, right) @ init.ravel()).reshape(init.shape)

    live, blank, exact, parked = [
        drive(setting) for setting in (marked, clear, tuned, (np.eye(3), np.eye(3)))
    ]
    modes = {
        "native_sharp": (live, live, parked),
        "clear_sharp": (blank, blank, parked),
        "engineered_cubic_sharp": (exact, exact, parked),
        "installed_scalar_after_drive": (OMEGA * live, live, parked),
        "single_spoiled_reference": (live, OMEGA.conjugate() * live, parked),
        "both_spoiled_references": (
            live,
            OMEGA.conjugate() * live,
            OMEGA.conjugate() * parked,
        ),
        "global_routing_phase": (OMEGA * live, OMEGA * live, OMEGA * parked),
    }
    laws = {
        name: source.detector(
            dict(zip(("sensing", "protected", "bypass"), arms, strict=True))
        )
        for name, arms in modes.items()
    }
    native = laws["native_sharp"]
    installed = laws["installed_scalar_after_drive"]
    for bench in native:
        np.testing.assert_allclose(
            native[bench], laws["global_routing_phase"][bench], atol=TOL
        )
        np.testing.assert_allclose(
            installed[bench], laws["both_spoiled_references"][bench], atol=TOL
        )
        np.testing.assert_allclose(
            installed[bench].sum(axis=1), native[bench].sum(axis=1), atol=TOL
        )
    np.testing.assert_allclose(
        installed["sensing/protected"],
        laws["single_spoiled_reference"]["sensing/protected"],
        atol=TOL,
    )
    return laws


def sampled_coherent(rng, law, enroll):
    started = counts(rng, enroll, WORK.STARTS)
    n = int(started[5:].sum())
    kept = [counts(rng, p, n).tolist() for p in law]
    np.testing.assert_allclose(np.asarray(kept) / n, law, atol=radius(n), rtol=0)
    return {"commissioning_counts": started.tolist(), "accepted": n, "counts": kept}


def panel(pair, marked, clear, calibrations, enroll, index):
    left, right, theta, phi, gap = calibrations
    prepared = code_preparations(left, right, pair)
    cubed_target = tuple(matching_turn(axes, 2 * np.pi / 3) for axes in (left, right))
    alternatives = {
        "native": marked,
        "clear_same_code": clear,
        "copied_moved_angle": (marked[0], matching_turn(right, theta)),
        "exact_real_cubic": cubed_target,
    }
    phase_laws = {}
    for arm, operators in alternatives.items():
        phases = {}
        for prep, incoming in prepared.items():
            returned = pair_rotation(*operators, incoming)
            phases[prep] = unmetered((returned, returned, incoming))
        phase_laws[arm] = phases
    for label, phase in [
        ("circle_at_moved", theta),
        ("circle_at_home", phi),
    ]:
        incoming = prepared[label]
        np.testing.assert_allclose(
            pair_rotation(*marked, incoming), np.exp(1j * phase) * incoming, atol=TOL
        )
    for label in ("circle_at_moved", "circle_at_home", "coherent_shared_circle"):
        incoming = prepared[label]
        np.testing.assert_allclose(
            pair_rotation(*cubed_target, incoming), OMEGA * incoming, atol=TOL
        )
        copied = pair_rotation(*alternatives["copied_moved_angle"], incoming)
        np.testing.assert_allclose(copied, np.exp(1j * theta) * incoming, atol=TOL)
    opposite = prepared["opposite_circle"]
    np.testing.assert_allclose(
        pair_rotation(*cubed_target, opposite), OMEGA.conjugate() * opposite, atol=TOL
    )
    sharp = sharp_banks(prepared["coherent_shared_circle"], marked, clear, cubed_target)
    bins = np.flatnonzero(
        np.sum(
            [law for tables in sharp.values() for law in tables.values()],
            axis=(0, 1, 2),
        ).ravel()
        > 1e-18
    )
    addresses = np.array(np.unravel_index(bins, source.SHAPE)).T
    for m, a, n, b in addresses:
        incoming = (m - (WORK.READY - a), n - (WORK.READY - b))
        assert all(i in range(3) for i in incoming)
    results = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, index])
        results.append(
            {
                "independent_angle_clocks": {
                    "moved": LINK.reset.clock(rng, theta),
                    "home": LINK.reset.clock(rng, phi),
                    "cubic": LINK.reset.clock(rng, 2 * np.pi / 3),
                    "bare_bypass": LINK.reset.clock(rng, 0),
                    "batteries": [LINK.reset.clock(rng, gap) for _ in range(2)],
                },
                "coherent_phase": {
                    arm: {
                        prep: {
                            bench: sampled_coherent(rng, law, enroll)
                            for bench, law in benches.items()
                        }
                        for prep, benches in instruments.items()
                    }
                    for arm, instruments in phase_laws.items()
                },
                "complete_sharp_work": {
                    arm: {
                        bench: source.acquire(rng, law, enroll, bins)
                        for bench, law in benches.items()
                    }
                    for arm, benches in sharp.items()
                },
            }
        )
    return {
        "operators": [theta, phi],
        "work_bins": addresses.tolist(),
        "stations": results,
    }


def run():
    context, settings, frames, _, _ = LINK.route.booking_records()
    dial, gap, gateway, meter, prep = LINK.clock_and_bookings(context, settings)
    _, _, admission = LINK.enrolled_link(prep)
    ray = LINK.booking(np.outer(LINK.I3[0], LINK.I3[1]), (0, 1), -1, prep[-1])
    pair = ray / np.sqrt(admission)
    WORK.transport.verify_herald(pair[..., None], gateway, meter)
    _, home, near, far, start, booking = RANGED.enrolled_graph(context)
    RANGED.certify_move((near[1], far[1]))
    archive = LINK.route.archive.RECEIPT
    owners = {
        int(row["owner"]): row
        for row in json.loads(gzip.decompress(archive.read_bytes()))["excerpts"]
    }
    hu, hc, hh = source.posted_words(owners[home[0]], home[1], dial, start)
    placements = {}
    for j, site in enumerate((near, far)):
        mu, mc, mh = source.posted_words(owners[site[0]], site[1], dial, start)
        enroll = HOLD.prefix(
            context, settings, frames, dial, 1 if j == 0 else 1 - 0.5**RANGED.CAP
        )
        panels = {}
        for wait in WORK.WAITS:
            # Calibrate the parked trial in the independently selected 128-sweep reference frame.
            left, theta = eigenframe(mu[wait or 128])
            right, phi = eigenframe(hu[wait or 128])
            for axes in (left, right):
                physical_cubic = (
                    dial @ matching_turn(axes, 2 * np.pi / 3) @ dial.conj().T
                )
                np.testing.assert_allclose(physical_cubic.imag, 0, atol=TOL)
            if wait == 0:
                theta = phi = 0
            panels[str(wait)] = {
                "ordered_words_sha256": [mh[wait], hh[wait]],
                **panel(
                    pair,
                    (mu[wait], hu[wait]),
                    (mc[wait], hc[wait]),
                    (left, right, theta, phi, gap),
                    enroll,
                    j * 1000 + wait,
                ),
            }
        placements[str(j + 2)] = {"endpoints": [site, home], "holds": panels}
    return {
        "protocol_sha256": digest(HERE / "DESIGN.md"),
        "previous_native_source_sha256": digest(source.RECEIPT),
        "archive_sha256": digest(archive),
        "start_sweep": start,
        "booking": booking,
        "enrollment_starts": WORK.STARTS,
        "station_seeds": SEEDS,
        "coherent_analyzers": ["X", "Y", "positive_root", "negative_root"],
        "work_analyzers": ["X", "Y"],
        "battery_ready": WORK.READY,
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
        raise SystemExit("Collective native-centre replay differed from the receipt")
    print(
        "Verified the physical circular angles and complete independent work records."
    )


if __name__ == "__main__":
    main()
