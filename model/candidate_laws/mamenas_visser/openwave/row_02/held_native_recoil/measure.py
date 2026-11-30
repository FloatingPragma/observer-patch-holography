"""Read held winding, phase and refusals on a native word with one active turn."""

import argparse
import json
from itertools import permutations
from math import sqrt
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest as file_digest, radius
from ...row_11.large_slice.lepton_search import spectator_work_meter as archive
from ..cyclic_recoil_refinement import verify as optical
from ..direction_mixing.native_word import shared_word
from ..matched_native_flight.measure import phase as read_phase
from ..released_energy_receiver.control_reset import clock

RECEIPT = Path(__file__).with_name("records.json")
SOURCE_PORT = 8
LENGTHS = (5, 7)
WINDINGS = (0, 1, -1, 2, -2)
HOLDS = (1, 2)
SHOTS = 2**48
SEEDS = (305101, 305119)


def circuit(length):
    """Enroll the lexically first closed route with an off-route witness."""
    seams = set(archive.lab.law.LABELLING)
    others = sorted(set(range(12)) - {SOURCE_PORT})
    adjacent = {p for p in others if tuple(sorted((SOURCE_PORT, p))) in seams}
    for tail in permutations(others, length - 1):
        loop = SOURCE_PORT, *tail
        unused = adjacent.difference(loop)
        if unused and all(
            tuple(sorted((a, b))) in seams
            for a, b in zip(loop, (*tail, SOURCE_PORT), strict=True)
        ):
            return loop, min(unused)
    raise ValueError("No enrolled loop with a witness")


def checked_turn(witness_port):
    """Verify a retained minus with the inferred witness return on the full stock."""
    seam = tuple(sorted((SOURCE_PORT, witness_port)))
    native = archive.lab.sim.rotation(*seam, 1)
    np.testing.assert_allclose(native.imag, 0, atol=1e-13)
    clear_values, clear_vectors = np.linalg.eig(native[:3, :3])
    marked_turn = native[3:, 3:]
    marked_values, marked_vectors = np.linalg.eig(marked_turn)
    order = np.argsort(np.angle(marked_values))
    clear = np.r_[clear_vectors[:, np.argmin(abs(clear_values - 1))], np.zeros(3)]
    witness = np.r_[clear_vectors[:, np.argmax(np.angle(clear_values))], np.zeros(3)]
    np.testing.assert_allclose(native @ clear, clear, atol=1e-13)
    np.testing.assert_allclose(np.vdot(clear, witness), 0, atol=1e-13)
    for ray in (clear, *np.eye(6)[3:]):
        pair = np.outer(ray, witness)
        plus = (pair + pair.T) / 2
        minus = native @ ((pair - pair.T) / 2) @ native.T
        retained = minus @ (native @ witness).conj()
        np.testing.assert_allclose(retained, native @ ray / 2, atol=1e-13)
        np.testing.assert_allclose(np.vdot(plus, plus), 0.5, atol=1e-13)
        np.testing.assert_allclose(np.vdot(minus, minus), 0.5, atol=1e-13)
    return marked_turn, marked_vectors[:, order], np.angle(marked_values[order])


def loss_and_return(incoming, edges, turn, periods):
    """Keep first refused sign or witness miss, then the surviving amplitude."""
    wave = incoming.copy()
    previous = 1.0
    losses = []
    for _ in range(periods):
        for stage in (*edges, turn, *edges[::-1]):
            wave = stage @ wave
            weight = float(np.vdot(wave, wave).real)
            assert weight <= previous + 1e-13
            lost = max(previous - weight, 0.0)
            if stage is turn:
                # Minus and successful return have probabilities 1/2 and 1/4.
                losses.extend((previous / 2, previous / 4))
                np.testing.assert_allclose(lost, previous * 3 / 4, atol=1e-13)
            else:
                losses.append(lost)
            previous = weight
    np.testing.assert_allclose(sum(losses) + previous, 1, atol=1e-13)
    return losses, wave


def detector_program(loop, witness, raw):
    size = len(loop)
    native, eigenrays, phases = checked_turn(witness)
    positions = np.arange(size)
    fourier = np.exp(2j * np.pi * np.outer(positions, positions) / size) / np.sqrt(size)
    activated = np.eye(3 * size)
    activated[:3, :3] = native.real
    edges = [np.kron(edge, np.eye(3)) for edge in shared_word(loop)[:size]]
    # All scenarios have identical scheduled appointments and acceptance rules.
    modes = {
        "archived_source": (raw, activated / 2),
        "positive_circular": (eigenrays[:, 2], activated / 2),
        "opposite_circular": (eigenrays[:, 0], activated / 2),
        "turn_parked": (eigenrays[:, 2], np.eye(3 * size) / 2),
    }
    laws = {}
    for label, (line, turn) in modes.items():
        laws[label] = {}
        for periods in HOLDS:
            laws[label][periods] = {}
            for k in WINDINGS:
                ray = np.kron(fourier[:, k], line)
                losses, returned = loss_and_return(ray, edges, turn, periods)
                winding = fourier.conj().T @ returned.reshape(size, 3)
                weighted_places = np.sum(abs(winding) ** 2, axis=1)
                kept = float(weighted_places.sum())
                amplitude = np.vdot(ray, returned)
                laws[label][periods][k] = (losses, kept, amplitude, weighted_places)
    np.testing.assert_allclose(
        abs(eigenrays.conj().T @ raw)[[0, 2]],
        np.repeat(abs(eigenrays[:, 0].conj() @ raw), 2),
        atol=1e-13,
    )
    return laws, phases


def sample(rng, data, winding):
    losses, kept, amplitude, placements = data
    # This is a separate terminal reader. The reference arm idles, so
    # the clock contrasts read the overlap with the ORIGINAL winding.
    clock = []
    for component in (amplitude.real, amplitude.imag):
        terminal = 0.25 * (1 + kept + 2 * np.array([1, -1]) * component)
        draw = counts(rng, [*np.array(losses) / 2, *terminal], SHOTS)
        clock.append({"refusals": draw[:-2].tolist(), "clock_counts": draw[-2:].tolist()})
    distribution = counts(rng, [*losses, *placements], SHOTS)
    returned = distribution[len(losses):]
    denominator = int(sum(returned))
    changed = 1 - returned[winding] / denominator
    error = radius(denominator)
    return {
        "clock": clock,
        "refusals_and_terminal_windings": distribution.tolist(),
        "changed_winding_interval": [max(0, changed - error), min(1, changed + error)],
    }


def even_gaps(banks, periods):
    angles = {k: read_phase(*r["clock"]) for k, r in banks.items()}
    zero, e_zero = angles[0]
    result = {}
    for k in (1, 2):
        plus, e_plus = angles[k]
        minus, e_minus = angles[-k]
        phase = np.angle(np.exp(1j * (plus + minus - 2 * zero)))
        value = -phase / (2 * periods)
        error = (e_plus + e_minus + 2 * e_zero) / (2 * periods)
        result[k] = [float(value - error), float(value + error)]
    return result


def station(rng, program, orbital_spacing):
    output = {}
    for label, by_period in program.items():
        output[label] = {}
        for periods, data in by_period.items():
            banks = {k: sample(rng, law, k) for k, law in data.items()}
            gaps = even_gaps(banks, periods)
            output[label][periods] = {"counts": banks, "even_gap": gaps}
            if label == "positive_circular":
                assert gaps[1][0] > 0 and gaps[2][0] > 0
                assert all(banks[k]["changed_winding_interval"][0] > 0.03 for k in (1, -1, 2, -2))
                output[label][periods]["gap_ratio"] = [
                    gaps[2][0] / gaps[1][1], gaps[2][1] / gaps[1][0]
                ]
            elif label == "opposite_circular":
                assert gaps[1][1] < 0 and gaps[2][1] < 0
            else:
                assert all(lo <= 0 <= hi for lo, hi in gaps.values())
    positive = output["positive_circular"]
    assert positive[1]["even_gap"][1][1] < positive[2]["even_gap"][1][0]
    return {"independent_orbital_clock": clock(rng, orbital_spacing), "comparisons": output}


def held_optical_forecast():
    """Check the second momentum using the first and an independent standing clock."""
    datasets = []
    for donor in optical.read()["donors"]:
        rest_low, rest_high = donor["joint_rest_interval"]
        resolutions = {}
        for resolution in ("coarse", "fine"):
            key = f"{resolution}_moving_phase"
            first, second = (donor["transfers"][k] for k in (1, 2))
            np.testing.assert_allclose(
                second["signed_momenta"], 2 * np.array(first["signed_momenta"]), atol=1e-13
            )
            e1_low, e1_high = first[key]
            e2_low, e2_high = second[key]
            prediction = (4 * e1_low**2 - 3 * rest_high**2, 4 * e1_high**2 - 3 * rest_low**2)
            residual = (prediction[0] - e2_high**2, prediction[1] - e2_low**2)
            assert residual[0] > 0
            resolutions[resolution] = {
                "predicted_second_moving_phase": [sqrt(x) for x in prediction],
                "held_second_moving_phase": [e2_low, e2_high],
                "squared_residual": residual,
            }
        datasets.append({"source": donor["source"], "resolutions": resolutions})
    return datasets


def measure():
    _, words, stocks, capture_sha256 = archive.enrolled()
    assert int(words[0]) == 1 << SOURCE_PORT
    results = []
    for size in LENGTHS:
        loop, witness = circuit(size)
        program, phases = detector_program(loop, witness, stocks[0, SOURCE_PORT])
        cohort = [
            station(np.random.default_rng([seed, size]), program, phases[2]) for seed in SEEDS
        ]
        for lab in cohort:
            for hold in HOLDS:
                ratio = lab["comparisons"]["positive_circular"][hold]["gap_ratio"]
                if size == 5:
                    assert ratio[1] < 2
                else:
                    assert 2 < ratio[0] < ratio[1] < 4
        results.append(
            {
                "loop": loop,
                "witness": witness,
                "native_turn_orbital_phases": phases.tolist(),
                "stations": cohort,
            }
        )
    return {
        "archive_capture_sha256": capture_sha256,
        "source_receipt_sha256": file_digest(archive.lab.RECEIPT),
        "refined_optical_receipt_sha256": file_digest(optical.HERE / "records.json.gz"),
        "core_row": 6396870,
        "source_port": SOURCE_PORT,
        "starts_per_bank": SHOTS,
        "seeds": SEEDS,
        "physical_anchor_keV": 511,
        "conditional_targets_keV_by_pc_over_anchor": {
            ratio: 511 * (sqrt(1 + ratio**2) - 1) for ratio in (1, 2)
        },
        "existing_optical_recoil_holdout": held_optical_forecast(),
        "routes": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    payload = json.dumps(measure(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(payload)
    elif RECEIPT.read_text() != payload:
        raise SystemExit("Held native recoil receipt differs")
    print("Verified held winding, phase, conjugate and parked comparisons.")


if __name__ == "__main__":
    main()
