"""Compare material and route phase using a protected local interrogation."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..referenced_colour_work import __main__ as prior

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
WORK = prior.work
SEEDS = (223109, 223111)
K = np.arange(3)
SHAPE = (3, WORK.LEVELS, 3, WORK.LEVELS)
FACTOR = prior.OMEGA**K
TOL = WORK.TOL


def outer_read(sensing, reference, quadrature):
    """Return local sign then Fourier port, keeping the sharp work words."""
    local = np.stack([reference + sign * quadrature * sensing for sign in (1, -1)])
    joint = np.einsum("pk,sk...->sp...", prior.F3, local) / 6
    return abs(joint) ** 2


def sharp_read(sensing, reference, quadrature, k):
    return (
        abs(np.stack([reference[k] + s * quadrature * sensing[k] for s in (1, -1)]) / 2)
        ** 2
    )


def branches(moved, home, pair):
    """Build the controlled address operation in both arms of the local bench."""
    turns = np.array([np.eye(3), moved, moved @ moved])
    initial = np.zeros(SHAPE, dtype=complex)
    initial[:, WORK.READY, :, WORK.READY] = pair[:, :, 0]
    far_battery = WORK.lift(home)
    driven = np.array(
        [
            (np.kron(WORK.lift(pulse), far_battery) @ initial.ravel()).reshape(SHAPE)
            for pulse in turns
        ]
    )
    return driven, prior.registered_transitions(prior.moved_reference(turns))


def resolved_laws(driven):
    factor = FACTOR.reshape(3, 1, 1, 1, 1)
    phased = driven * factor
    conjugate = driven * factor.conj()
    parked = np.repeat(driven[0:1], 3, axis=0)
    empty = np.zeros_like(driven)
    arms = {
        "native_matched": (driven, driven),
        "native_vs_parked": (driven, parked),
        "material_plus": (phased, driven),
        "material_minus": (conjugate, driven),
        "routing_plus": (phased, phased),
        "routing_minus": (conjugate, conjugate),
        "blind_both_material_rails": (phased, phased),
        # Shift the protected rail by -phase and the exterior route by +phase.
        "spoof_reference_and_route": (
            driven * factor,
            (driven * factor.conj()) * factor,
        ),
    }
    laws = {}
    for name, (sensor, reference) in arms.items():
        laws[name] = np.stack([outer_read(sensor, reference, q) for q in (1, -1j)])
    copied = np.array(
        [[outer_read(phased, empty, q), outer_read(empty, driven, q)] for q in (1, -1j)]
    )
    # The axis after the quadrature in this separate bank is the copied rail bit.
    np.testing.assert_allclose(
        copied.sum(axis=1), copied.sum(axis=1)[:, ::-1], atol=TOL
    )
    np.testing.assert_allclose(
        laws["material_plus"], laws["spoof_reference_and_route"], atol=TOL
    )
    np.testing.assert_allclose(
        laws["routing_plus"], laws["blind_both_material_rails"], atol=TOL
    )
    for name in ("routing_plus", "routing_minus"):
        np.testing.assert_allclose(
            laws[name].sum(axis=2), laws["native_matched"].sum(axis=2), atol=TOL
        )
    for name, law in laws.items():
        np.testing.assert_allclose(law.sum(axis=(1, 2, 3, 4, 5, 6)), 1, atol=TOL)
        if name != "native_vs_parked":
            np.testing.assert_allclose(
                law.sum(axis=(1, 2)), laws["native_matched"].sum(axis=(1, 2)), atol=TOL
            )
    for name, expectation in (
        ("native_matched", 1),
        ("routing_plus", 1),
        ("material_plus", 0),
        ("material_minus", 0),
    ):
        sign = laws[name][0, 0].sum() - laws[name][0, 1].sum()
        np.testing.assert_allclose(sign, expectation, atol=TOL)
    sharp = {
        str(k): {
            name: np.stack([sharp_read(*arms[name], q, k) for q in (1, -1j)])
            for name in ("material_plus", "routing_plus")
        }
        for k in (1, 2)
    }
    for k, pair in sharp.items():
        turn = FACTOR[int(k)]
        comparator = pair["material_plus"]
        np.testing.assert_allclose(
            comparator[:, 0] - comparator[:, 1],
            np.array([turn.real, turn.imag])[:, None, None, None, None]
            * comparator.sum(axis=1),
            atol=TOL,
        )
    return laws, copied, sharp


def retain(rng, law, enrollment, bins):
    admitted = counts(rng, enrollment, WORK.STARTS)
    n = int(admitted[5:].sum())
    tally = np.stack([counts(rng, axis, n) for axis in law])
    np.testing.assert_allclose(tally / n, law, atol=radius(n), rtol=0)
    flat = tally.reshape(*tally.shape[:-4], -1)
    stored = flat[..., bins]
    assert np.all(stored.reshape(2, -1).sum(axis=1) == n)
    return {
        "commissioning_counts": admitted.tolist(),
        "accepted": n,
        "counts": stored.tolist(),
    }


def panel(left, right, pair, enroll, seed_code):
    driven, reference = branches(left, right, pair)
    laws, copied, sharp = resolved_laws(driven)
    bins = np.flatnonzero(laws["native_matched"].sum(axis=(0, 1, 2)).ravel() > 1e-18)
    addresses = np.array(np.unravel_index(bins, SHAPE)).T
    for m, a, n, b in addresses:
        assert (m - (WORK.READY - a), n - (WORK.READY - b)) in WORK.BRANCHES
    if seed_code % 1000:
        raw = laws["native_vs_parked"]
        assert raw[0, 0].sum() - raw[0, 1].sum() < 0.96
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, seed_code])
        stations.append(
            {
                "rail_transition_calibration": {
                    rail: prior.calibrate(rng, reference)
                    for rail in ("sensing", "protected")
                },
                "joined_reads": {
                    name: retain(rng, law, enroll, bins) for name, law in laws.items()
                },
                "copied_local_rail": retain(rng, copied, enroll, bins),
                "sharp_outer_address": {
                    k: {
                        name: retain(rng, law, enroll, bins)
                        for name, law in arms.items()
                    }
                    for k, arms in sharp.items()
                },
            }
        )
    return {
        "work_bin_addresses": addresses.tolist(),
        "posted_reference": {key: [z.real, z.imag] for key, z in reference.items()},
        "stations": stations,
    }


def run():
    link, hold, ranged = WORK.link, WORK.hold, WORK.ranged
    source, settings, frames, _, _ = link.route.booking_records()
    dial, gap, gateway, meter, preparation = link.clock_and_bookings(source, settings)
    _, _, admission = link.enrolled_link(preparation)
    ray = link.booking(np.outer(link.I3[0], link.I3[1]), (0, 1), -1, preparation[-1])
    pair = ray[..., None] / np.sqrt(admission)
    WORK.transport.verify_herald(pair, gateway, meter)
    _, home, near, far, start, booking = ranged.enrolled_graph(source)
    ranged.certify_move((near[1], far[1]))
    archive = link.route.archive.RECEIPT
    owners = {
        int(row["owner"]): row
        for row in json.loads(gzip.decompress(archive.read_bytes()))["excerpts"]
    }
    home_turns, _ = hold.endpoint_turns(owners[home[0]], home[1], dial, start)
    placements = {}
    for i, site in enumerate((near, far)):
        turns, _ = hold.endpoint_turns(owners[site[0]], site[1], dial, start)
        enroll = hold.prefix(
            source, settings, frames, dial, 1 if i == 0 else 1 - 0.5**ranged.CAP
        )
        placements[str(i + 2)] = {
            "endpoints": [site, home],
            "holds": {
                str(wait): panel(
                    turns[wait], home_turns[wait], pair, enroll, 1000 * i + wait
                )
                for wait in WORK.WAITS
            },
        }
    clocks = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, 33])
        clocks.append(
            {
                "independent_matter_meter_periods": [
                    link.reset.clock(rng, gap) for _ in range(2)
                ],
                "local_sensing_plate_orientation": {
                    code: link.reset.clock(rng, sign * 2 * np.pi / 3)
                    for code, sign in (("plus", 1), ("minus", -1))
                },
            }
        )
    return {
        "protocol_sha256": digest(HERE / "DESIGN.md"),
        "archive_sha256": digest(archive),
        "prior_work_phase_sha256": digest(prior.RECEIPT),
        "start_sweep": start,
        "booking": booking,
        "enrollment_starts": WORK.STARTS,
        "calibration_starts": prior.CAL_STARTS,
        "station_seeds": SEEDS,
        "battery_ready": WORK.READY,
        "standard_count_axes": [
            "local_quadrature",
            "local_sign",
            "outer_fourier_port",
            "work_bin",
        ],
        "outer_port_eigenvalues": [0, 1, -1],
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
        raise SystemExit("Local centre records differ from their saved receipt")
    print(
        "Verified local centre read before route reunion, on both metered placements."
    )


if __name__ == "__main__":
    main()
