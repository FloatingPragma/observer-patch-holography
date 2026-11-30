"""Read mark and supplied work store on the same archived bridge arrival."""

import argparse
from hashlib import sha256
import json
from math import pi
from pathlib import Path

import numpy as np
from sympy import Matrix, simplify, sqrt

from ..lepton_search import bridge_phase_read as bridge


RECEIPT = Path(__file__).with_name("records.json")
LEVELS = 5
COLD_STORE = 2
SEEDS = (870137, 870161)
SHOTS = 2**22
TOL = 3e-12


def store_lift(rotation):
    """Apply the turn on complete material-plus-store energy shells."""
    joint = np.eye(3 * LEVELS, dtype=complex)
    for total in range(2, LEVELS):
        shell = [line * LEVELS + total - line for line in range(3)]
        joint[np.ix_(shell, shell)] = rotation
    dial = (np.arange(3)[:, None] + np.arange(LEVELS)).ravel()
    np.testing.assert_allclose(
        joint.conj().T @ joint, np.eye(len(dial)), atol=TOL, rtol=0
    )
    np.testing.assert_array_equal((dial[:, None] - dial) * joint, 0)
    return joint


def turns(candidate, clipped):
    path = candidate["path"]
    first, last = map(tuple, candidate["clock_port_pairs"])
    cases = [
        first,
        *bridge.line.internal_pairs(path["first_internal_relay"]),
        tuple(path["ports"][2:4]),
        *bridge.line.internal_pairs(path["second_internal_relay"]),
        last,
    ]
    references, _ = bridge.native.spectrum(*first, clipped[0])[1]
    basis = references[3:]
    return [
        basis.conj().T @ bridge.native.sim.rotation(*pair, count)[3:, 3:] @ basis
        for pair, count in zip(cases, clipped, strict=True)
    ]


def continued_word(turns, address_phase):
    """Continue the unique far-arrival branch, with an optional address phase."""
    products = []
    for signs in bridge.SIGNS:
        product = np.eye(turns[0].shape[0], dtype=complex)
        for i, (sign, turn) in enumerate(zip(signs, turns, strict=True), 1):
            if sign < 0:
                product = turn @ product
            # On a far arrival the marked branch is at the next address.
            # A plate at that address therefore contributes a scalar here.
            product *= np.exp(1j * i * address_phase)
        products.append(product)
    return np.array(products)


def passive_clock_witness(candidate, schedules):
    """Find two separately booked marked rotations that share no eigenline."""
    assert all(schedule[1][4:6] == [2, 2] for schedule in schedules)
    pairs = bridge.line.internal_pairs(candidate["path"]["second_internal_relay"])
    golden = (1 + sqrt(5)) / 2
    coordinates = (-1, 0, 1, 1 - golden, golden - 1)
    frame = []
    for vector in bridge.native.law.port_vectors()[1]:
        exact = [min(coordinates, key=lambda c: abs(float(c) - v)) for v in vector]
        np.testing.assert_allclose(
            np.asarray(exact, dtype=float), vector, atol=TOL, rtol=0
        )
        frame.append(Matrix(exact))

    axes = []
    for p, q in pairs:
        # With two negatives among eight bookings the native contrast is one.
        axis = frame[p] + frame[q] + frame[p].cross(frame[q]) / 2
        axes.append(axis)
        turn = bridge.native.sim.rotation(p, q, 2)[3:, 3:].real
        surveyed = (turn - turn.T)[[2, 0, 1], [1, 2, 0]]
        assert np.linalg.norm(surveyed) > 0.01
        np.testing.assert_allclose(
            np.cross(surveyed, np.asarray(axis, dtype=float).ravel()),
            0,
            atol=TOL,
            rtol=0,
        )
    cross = axes[0].cross(axes[1]).applyfunc(simplify)
    angle_sq_over_pi_sq = [simplify(axis.dot(axis) / 400) for axis in axes]
    assert cross[0].is_negative and all(0 < angle < 1 for angle in angle_sq_over_pi_sq)
    return {
        "single_negative_internal_pairs": pairs,
        "clipped_count_each": 2,
        "axis_cross_exact": list(map(str, cross)),
        "turn_angle_squared_over_pi_squared": list(map(str, angle_sq_over_pi_sq)),
    }


def phase_residual(words, metered):
    """Compare the existing signed X/Y output with and without the sharp store."""
    residual = 0.0
    eye = np.eye(3)
    for low, high in bridge.LINE_PAIRS:
        for phase in (1, 1j):
            for direction in (-1, 1):
                ray = (eye[low] + direction * phase * eye[high]) / np.sqrt(2)
                ordinary = float(np.mean(abs(ray.conj() @ words @ ray) ** 2))
                initial = np.zeros((3, LEVELS), complex)
                initial[:, COLD_STORE] = ray
                output = (metered @ initial.ravel()).reshape(-1, 3, LEVELS)
                reading = float(np.mean(np.sum(abs(ray.conj() @ output) ** 2, axis=1)))
                residual = max(residual, abs(ordinary - reading))
    return residual


def one_setting(candidate, schedule):
    sweeps, clipped, gap, archived_words = schedule
    native_turns = turns(candidate, clipped)
    words = continued_word(native_turns, 0)
    np.testing.assert_allclose(words, archived_words, atol=TOL, rtol=0)
    lifted = [store_lift(turn) for turn in native_turns]
    metered = continued_word(lifted, 0)
    np.testing.assert_allclose(
        metered, [store_lift(word) for word in words], atol=TOL, rtol=0
    )
    # Search for a directed read in the full sign-conditioned arrival effect.
    # These supplied kicks shift the mark's address phase at each stop.
    phase_errors = []
    for angle in (-pi / 3, pi / 3, -pi / 5, pi / 5):
        for operations, reference in ((native_turns, words), (lifted, metered)):
            shifted = continued_word(operations, angle)
            expected = (
                np.exp(1j * angle * sum(range(1, len(operations) + 1))) * reference
            )
            residual = float(np.max(abs(shifted - expected)))
            assert residual < TOL
            phase_errors.append(residual)

    initial = np.eye(3 * LEVELS)[:, COLD_STORE::LEVELS]
    probabilities = abs(metered @ initial) ** 2
    probabilities = probabilities.reshape(len(words), 3, LEVELS, 3)
    np.testing.assert_allclose(
        probabilities.sum(axis=2), abs(words) ** 2, atol=TOL, rtol=0
    )
    labels = np.arange(3)[:, None, None] + np.arange(LEVELS)[None, :, None]
    allowed = labels == COLD_STORE + np.arange(3)[None, None, :]
    np.testing.assert_array_equal(probabilities[:, ~allowed], 0)
    store_banks = []
    starts_prob = probabilities * bridge.ARRIVAL / len(words)
    for seed in SEEDS:
        rng = np.random.default_rng([seed, *sweeps])
        active = []
        parked = []
        for incoming in range(3):
            accepted = starts_prob[:, :, :, incoming]
            p = np.r_[1 - bridge.ARRIVAL, accepted.ravel()]
            draws = rng.multinomial(SHOTS, p / p.sum())
            n = int(draws[0])
            events = draws[1:].reshape(accepted.shape)
            np.testing.assert_array_equal(events[:, ~allowed[:, :, incoming]], 0)
            active.append(
                {
                    "no_arrival": n,
                    "counts_by_sign_terminal_line_store_level": events.tolist(),
                }
            )
            park = rng.binomial(SHOTS, bridge.ARRIVAL)
            parked.append(
                {
                    "no_arrival": SHOTS - park,
                    "arrived_without_store_or_line_change": park,
                }
            )
        store_banks.append({"seed": seed, "active": active, "parked": parked})

    return {
        "sweeps": sweeps,
        "clipped_settings": clipped,
        "shared_orbital_gap_radians_per_booked_reference": gap,
        "maximum_address_phase_quotient_residual": max(phase_errors),
        "largest_clock_quadrature_probability_shift_from_sharp_store": phase_residual(
            words, metered
        ),
        "conditional_line_transition_probabilities": (abs(words) ** 2)
        .mean(axis=0)
        .tolist(),
        "station_banks": store_banks,
    }


def run():
    source = bridge.BOOKINGS.read_bytes()
    seal = json.loads(source)
    candidate = next(
        item
        for item in seal["candidates"]
        if item["path"]["owner_rows"][0] == bridge.SOURCE_ROW
    )
    schedules = list(bridge.setups(candidate))
    settings = [one_setting(candidate, schedule) for schedule in schedules]
    summary = {
        "prepared_starts_per_arm": len(settings) * len(SEEDS) * 3 * SHOTS,
        "active_arrivals": 0,
        "active_store_debits": 0,
        "active_store_credits": 0,
        "active_unchanged_store": 0,
        "parked_arrivals_without_store_change": 0,
    }
    for setting in settings:
        for station in setting["station_banks"]:
            for bank in station["active"]:
                counts = np.array(bank["counts_by_sign_terminal_line_store_level"]).sum(
                    axis=(0, 1)
                )
                assert int(counts.sum()) + bank["no_arrival"] == SHOTS
                summary["active_arrivals"] += int(counts.sum())
                summary["active_store_debits"] += int(counts[:COLD_STORE].sum())
                summary["active_store_credits"] += int(counts[COLD_STORE + 1 :].sum())
                summary["active_unchanged_store"] += int(counts[COLD_STORE])
            for bank in station["parked"]:
                summary["parked_arrivals_without_store_change"] += bank[
                    "arrived_without_store_or_line_change"
                ]
    return {
        "booking_receipt_sha256": sha256(source).hexdigest(),
        "archive_uri": seal["archive_uri"],
        "archive_etag": seal["archive_etag"],
        "source_core_row": bridge.SOURCE_ROW,
        "accepted_arrival_probability_per_original_start": bridge.ARRIVAL,
        "controls": "parked turns and same arrival under four supplied address-phase kicks",
        "store_scope": "supplied five-level work store in the common endpoint rung convention",
        "original_starts_per_station_arm_setting_and_rung": SHOTS,
        "initial_store_rung": COLD_STORE,
        "comparison_sign_words": bridge.SIGNS,
        "passive_endpoint_clock_exclusion": passive_clock_witness(candidate, schedules),
        "summary": summary,
        "settings": settings,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    payload = json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(payload)
    elif RECEIPT.read_text() != payload:
        raise SystemExit("Bridge store observations differ from the frozen receipt")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
