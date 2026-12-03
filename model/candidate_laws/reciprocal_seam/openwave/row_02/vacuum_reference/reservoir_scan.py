"""Sensitivity control for a supplied vacuum/weak-singlet conversion.

The field meter, couplings, reference cost and synthetic fixture gaps are
specified here. The fitted model consumes only the field settings and
detector count arrays. This experiment is not a native repair operation.
"""

import argparse
import json

import numpy as np


REFERENCE_GAP = 5 / 8
COUPLING = 1 / 2
EXPOSURE = 3 / 2
SHOTS = 262_144
SCAN = np.arange(32, 121, dtype=float) / 32
HOLDOUT = np.array([69, 133, 221]) / 64
FIT_CENTRES = np.arange(4096, 14_337, dtype=float) / 4096
STOP_HALF_BIN = 1 / 8192
CLOCK_EXPOSURE = 1 / 2
CLOCK_SHOTS = 2**24
CLOCK_SET = np.concatenate((SCAN, HOLDOUT))
SIMULTANEOUS_ERROR = np.sqrt(np.log(2 * len(CLOCK_SET) / 0.0025) / (2 * SHOTS))
CLOCK_ERROR = np.sqrt(np.log(4 * len(CLOCK_SET) / 0.005) / (2 * CLOCK_SHOTS))
CLOCK_FREQUENCY_RADIUS = float(np.arcsin(2 * np.sqrt(2) * CLOCK_ERROR) / CLOCK_EXPOSURE)
# p_upper = |<s|exp(-itH)|f>|^2/2 has derivative bounded by t
# separately with respect to the drive and gap, by Duhamel's bound.
MODEL_PAD = EXPOSURE * (CLOCK_FREQUENCY_RADIUS + STOP_HALF_BIN)


def gauge_control():
    """Exact vanishing of the combined generators on the unnormalised contraction."""
    unit = np.eye(2, dtype=complex)
    upper_lower_contraction = unit.reshape(-1)
    generators = (
        np.array([[0, 1], [1, 0]], dtype=complex) / 2,
        np.array([[0, -1j], [1j, 0]], dtype=complex) / 2,
        np.diag([1, -1]) / 2,
        -unit / 2,
        np.diag([0, -1]),
    )
    for stock in generators:
        total = np.kron(stock, unit) - np.kron(unit, stock.T)
        assert np.array_equal(total @ upper_lower_contraction, np.zeros(4))
    return ["weak_x", "weak_y", "weak_z", "hypercharge", "electric_charge"]


def field_clock_calibration(seed=909):
    """Independently interrogate the uncoupled field quantum with a clock."""
    rng = np.random.default_rng(seed)
    phase = CLOCK_EXPOSURE * CLOCK_SET
    plus = np.column_stack((1 + np.cos(phase), 1 + np.sin(phase))) / 2
    counts = rng.binomial(CLOCK_SHOTS, plus)
    xy = 2 * counts / CLOCK_SHOTS - 1
    measured = np.arctan2(xy[:, 1], xy[:, 0]) / CLOCK_EXPOSURE
    assert np.max(np.abs(measured - CLOCK_SET)) <= CLOCK_FREQUENCY_RADIUS
    return measured, counts


def transfer(drive, threshold, coupling=COUPLING):
    half_detuning = (drive - threshold) / 2
    rotation = np.sqrt(coupling**2 + half_detuning**2)
    return np.square(coupling * np.sinc(rotation * EXPOSURE / np.pi) * EXPOSURE)


def fit(readings, drive_reads):
    rates = readings / SHOTS
    expected = transfer(drive_reads[:, None], FIT_CENTRES[None, :]) / 2
    residual = np.abs(rates[:, None] - expected).max(axis=0)
    eligible = FIT_CENTRES[residual <= SIMULTANEOUS_ERROR + MODEL_PAD]
    if not len(eligible):
        raise AssertionError("No threshold compatible with the detector readings")
    return eligible, FIT_CENTRES[residual.argmin()]


def probabilities(drive, threshold, coupling=COUPLING):
    converted = transfer(drive, threshold, coupling)
    return np.column_stack((1 - converted, converted / 2, converted / 2))


def unitary(drive, threshold):
    # A diagonal-field and material energy before activation. The pulse
    # supplies an untuned off-diagonal conversion term.
    H = np.array([[drive, COUPLING], [COUPLING, threshold]])
    energy, states = np.linalg.eigh(H)
    U = (states * np.exp(-1j * energy * EXPOSURE)) @ states.T
    assert np.linalg.norm(U.conj().T @ U - np.eye(2), ord=np.inf) < 1e-12
    assert np.allclose(np.abs(U[[0, 1], [1, 0]]) ** 2, transfer(drive, threshold))
    return U


def run_fixture(rng, fixture_gap, measured_drives):
    threshold = fixture_gap + REFERENCE_GAP
    counts = np.array(
        [rng.multinomial(SHOTS, p) for p in probabilities(SCAN, threshold)]
    )
    eligible, selected = fit(counts[:, 1], measured_drives[: len(SCAN)])
    lower, upper = eligible[[0, -1]]
    inferred = [
        float(lower - REFERENCE_GAP - STOP_HALF_BIN),
        float(upper - REFERENCE_GAP + STOP_HALF_BIN),
    ]
    assert inferred[0] <= fixture_gap <= inferred[1]
    truth = probabilities(HOLDOUT, threshold)
    held = np.array([rng.multinomial(SHOTS, p) for p in truth])
    possible = transfer(measured_drives[len(SCAN) :, None], eligible[None, :]) / 2
    prop_error = SIMULTANEOUS_ERROR + MODEL_PAD
    held_lo = possible.min(axis=1) - prop_error
    held_hi = possible.max(axis=1) + prop_error
    held_rates = held[:, 1] / SHOTS
    assert np.all((held_rates >= held_lo) & (held_rates <= held_hi))
    # Withhold the transition term. The disconnected field can possess
    # energy while every shot leaves the receiving aperture vacant.
    assert np.all(probabilities(SCAN, threshold, coupling=0)[:, 1:] == 0)
    assert np.all(probabilities(SCAN, threshold, coupling=0)[:, 0] == 1)
    # Verify different decompositions into fixture energy and source cost
    # with identical count laws when their sum is preserved.
    offset = 1 / 4
    assert np.array_equal(
        probabilities(SCAN, threshold),
        probabilities(SCAN, (fixture_gap + offset) + (REFERENCE_GAP - offset)),
    )
    U = unitary(selected, threshold)
    prepared_source = np.array([1, 0])
    assert np.allclose(
        U.conj().T @ (U @ prepared_source), prepared_source, rtol=0, atol=1e-12
    )
    # Change of bare energy while the gate is on. Turning off the
    # coupling balances it by withdrawing the mean interaction energy.
    psi = U[:, 0]
    coupling_operator = np.array([[0, COUPLING], [COUPLING, 0]])
    switch_work = float(-np.vdot(psi, coupling_operator @ psi).real)
    field_loss = float(selected * abs(psi[1]) ** 2)
    material_and_reference_gain = float(threshold * abs(psi[1]) ** 2)
    assert abs(switch_work + field_loss - material_and_reference_gain) < 1e-12
    # Before transfer |F> has a field quantum and a vacant aperture.
    # After transfer |S> has an empty field and a conjugate reference
    # heralding either upper or lower. Only the upper count is fitted.
    return {
        "drive_scan_probabilities_or_counts": {
            "field_quanta_energy_grid": SCAN.tolist(),
            "counts_vacant_upper_lower": counts.tolist(),
        },
        "neutral_gap_interval": inferred,
        "best_neutral_gap": float(selected - REFERENCE_GAP),
        "fixture_gap_revealed_after_fit": fixture_gap,
        "holdout": {
            "drive": HOLDOUT.tolist(),
            "counts_vacant_upper_lower": held.tolist(),
            "predicted_upper_probability_intervals_including_sampling": np.column_stack(
                (held_lo, held_hi)
            ).tolist(),
        },
        "disconnected_fixture_occupied_clicks_exact": 0,
        "example_mean_energy_balance": {
            "field_loss": field_loss,
            "controller_switch_work": switch_work,
            "matter_and_reference_gain": material_and_reference_gain,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary", action="store_true", help="omit the full scan count registers"
    )
    args = parser.parse_args()
    assert not np.intersect1d(SCAN, HOLDOUT).size
    measured, clock_counts = field_clock_calibration()
    fixture_a, fixture_b = (
        run_fixture(np.random.default_rng(seed), gap, measured)
        for seed, gap in [(5421, 1.734375), (5422, 2.173828125)]
    )
    assert fixture_a["neutral_gap_interval"][1] < fixture_b["neutral_gap_interval"][0]
    if args.summary:
        for fixture in (fixture_a, fixture_b):
            del fixture["drive_scan_probabilities_or_counts"]
    calibration = {
        "two_quadrature_clock_exposure": CLOCK_EXPOSURE,
        "shots_per_quadrature": CLOCK_SHOTS,
        "frequency_radius": CLOCK_FREQUENCY_RADIUS,
        "largest_observed_frequency_error": float(np.max(np.abs(measured - CLOCK_SET))),
    }
    if not args.summary:
        calibration["pointers_positive_x_y"] = clock_counts.tolist()
        calibration["measured_frequencies"] = measured.tolist()
    print(
        json.dumps(
            {
                "scope": "Supplied proof-of-sensitivity fixture; no native neutral energy inferred",
                "drive_calibration": calibration,
                "joint_singlet_checked_generators": gauge_control(),
                "reference_gap_explicit_fixture_input": REFERENCE_GAP,
                "reference_transition": "Ready singlet to dual weak doublet complementary to the emitted weak stock",
                "indistinguishable_opposite_shift": 1 / 4,
                "coupling": COUPLING,
                "exposure": EXPOSURE,
                "shots_per_setting": SHOTS,
                "per_fixture_simultaneous_error": float(SIMULTANEOUS_ERROR),
                "fixtures": [fixture_a, fixture_b],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
