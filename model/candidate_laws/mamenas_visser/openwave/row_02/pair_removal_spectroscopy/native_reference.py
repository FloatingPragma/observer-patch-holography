"""Read a charged relocation with retained comparisons on the archived candidate."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, radius
from ...row_11.large_slice.lepton_search import spectator_work_meter as archive
from ..released_energy_receiver.control_reset import clock

RECEIPT = Path(__file__).with_name("native-reference.json")
SOURCE, RESERVOIR, WITNESS = 8, 1, 3
VISITS = (0, 1, 2, 3)
SHOTS = 2**28
SEEDS = (295001, 295013)
CONTROL_PHASE = 0.23
MODES = ("registered", "source_sensitive", "inventory_offset", "copied_address")
MARKED = np.repeat([0, 1], 3)
TOTAL = MARKED[:, None] + MARKED[None, :]


def normsq(wave):
    return float(np.vdot(wave, wave).real)


def project_sign(wave, lhs, rhs, sign):
    return (wave + sign * wave.swapaxes(lhs, rhs)) / 2


def eigenrays(turn, start):
    values, rays = np.linalg.eig(turn[start : start + 3, start : start + 3])
    order = np.argsort(np.angle(values))
    return np.angle(values[order]), rays[:, order]


def enroll():
    _, words, stocks, digest = archive.enrolled()
    assert int(words[0]) == 1 << SOURCE
    source_contacts = archive.lab.law.LABELLING
    assert (RESERVOIR, SOURCE) in source_contacts and (WITNESS, SOURCE) in source_contacts
    for port in (RESERVOIR, WITNESS):
        np.testing.assert_allclose(
            archive.lab.sim.rotation(port, SOURCE, 0), np.eye(6), atol=1e-14
        )
    turn = archive.lab.sim.rotation(WITNESS, SOURCE, 1)
    clear_phases, clear_rays = eigenrays(turn, 0)
    marked_phases, marked_rays = eigenrays(turn, 3)
    for phases in (clear_phases, marked_phases):
        np.testing.assert_allclose(phases, [-phases[2], 0, phases[2]], atol=1e-14)
    mark = np.r_[np.zeros(3), stocks[0, SOURCE]]
    reference = np.r_[clear_rays[:, 2], np.zeros(3)]
    witness = np.r_[clear_rays[:, 1], np.zeros(3)]
    levels = abs(marked_rays.conj().T @ mark[3:]) ** 2
    np.testing.assert_allclose(levels[0], levels[2], atol=1e-14)
    np.testing.assert_allclose(turn @ witness, witness, atol=1e-14)
    return mark, reference, witness, turn, clear_phases[2], marked_phases[2], levels, digest


def delay(wave, witness, turn):
    """Retain a negative sign and the same witness ray, recording both failures."""
    joint = wave[:, :, None] * witness
    plus = project_sign(joint, 0, 2, 1)
    minus = project_sign(joint, 0, 2, -1)
    turned = np.einsum("ia,kc,abc->ibk", turn, turn, minus, optimize=True)
    accepted = turned @ witness.conj()
    # Orthogonality kills the exchange term at the witness read in both arms.
    np.testing.assert_allclose(accepted, turn @ wave / 2, atol=1e-13)
    return accepted, normsq(plus), normsq(turned - accepted[:, :, None] * witness)


def sign_probabilities(mark, reference, witness, turn, visits, loaded, mode):
    original = np.outer(mark, reference)
    opening = project_sign(original, 0, 1, 1)
    # Either placement can be retained. The mark occupies exactly one of
    # the two ports even in the coherent comparison.
    np.testing.assert_allclose(opening[TOTAL != 1], 0, atol=1e-13)
    waves = [opening]
    if mode == "copied_address":
        waves = [opening * (MARKED[:, None] == location) for location in (0, 1)]
    ledger = [normsq(project_sign(original, 0, 1, -1))]
    for _ in range(visits):
        arms = [delay(wave, witness, turn) for wave in waves]
        ledger.extend([sum(arm[k] for arm in arms) for k in (1, 2)])
        phase = np.ones((6, 6), dtype=complex)
        if mode == "source_sensitive" and loaded:
            phase = np.exp(-1j * CONTROL_PHASE * MARKED[:, None])
        if mode == "inventory_offset":
            inventory = TOTAL + loaded
            phase = np.exp(-1j * CONTROL_PHASE * inventory * (inventory - 1) / 2)
        waves = [arm[0] * phase for arm in arms]
    terminal = [sum(normsq(project_sign(wave, 0, 1, q)) for wave in waves) for q in (1, -1)]
    probability = np.r_[ledger, terminal]
    np.testing.assert_allclose(probability.sum(), 1, atol=1e-13)
    np.testing.assert_allclose(sum(terminal), 0.5 * 0.25**visits, atol=1e-13)
    return probability


def compare(draws):
    outcomes = draws[-2:]
    starts = int(outcomes.sum())
    mean = float((outcomes[0] - outcomes[1]) / starts)
    return mean, radius(starts, width=2)


def measure():
    mark, reference, witness, turn, clear, marked, populations, digest = enroll()
    prepared = (mark, reference, witness, turn)
    laws = {}
    for mode in MODES:
        laws[mode] = {}
        for visits in VISITS:
            pair = [sign_probabilities(*prepared, visits, loaded, mode) for loaded in (0, 1)]
            for loaded, distribution in enumerate(pair):
                overlap = float(populations @ np.cos(visits * np.array([-marked, 0, marked])))
                bias = CONTROL_PHASE if mode == "source_sensitive" and loaded else 0
                expected = 0 if mode == "copied_address" else overlap * np.cos(visits * (clear + bias))
                terminal = distribution[-2:] / distribution[-2:].sum()
                np.testing.assert_allclose(terminal[0] - terminal[1], expected, atol=1e-13)
            laws[mode][visits] = pair
    for visits in VISITS:
        np.testing.assert_allclose(
            laws["inventory_offset"][visits], laws["registered"][visits], atol=1e-13
        )
        np.testing.assert_allclose(
            *laws["registered"][visits], atol=1e-13
        )
        if visits:
            assert laws["source_sensitive"][visits][1][-2] < laws["registered"][visits][1][-2]
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        reference_clocks = {"clear": clock(rng, clear), "marked": clock(rng, marked)}
        clear_interval, marked_interval = [
            np.asarray(reference_clocks[stock]["interval"]) for stock in ("clear", "marked")
        ]
        orbital_counts = counts(rng, populations, SHOTS)
        panels = {}
        for mode, by_visit in laws.items():
            panels[mode] = {}
            for visits, pair in by_visit.items():
                records = [counts(rng, distribution, SHOTS) for distribution in pair]
                (unloaded, e0), (loaded, e1) = [compare(draws) for draws in records]
                difference, error = loaded - unloaded, e0 + e1
                if mode == "source_sensitive" and visits:
                    assert difference + error < 0
                else:
                    assert abs(difference) <= error
                panels[mode][visits] = {
                    "observer_counts": [row.tolist() for row in records],
                    "terminal_signed_mean": [unloaded, loaded],
                    "loaded_minus_unloaded_interval": [difference - error, difference + error],
                }
                if mode == "registered":
                    forecast = (
                        orbital_counts @ np.cos(visits * marked_interval.mean() * np.arange(-1, 2))
                        / SHOTS
                    ) * np.cos(visits * clear_interval.mean())
                    calibration_error = 3 * radius(SHOTS) + visits * (
                        np.ptp(clear_interval) + np.ptp(marked_interval)
                    ) / 2
                    assert abs(unloaded - forecast) <= e0 + calibration_error
                    assert abs(loaded - forecast) <= e1 + calibration_error
                    panels[mode][visits]["independent_forecast_interval"] = [
                        forecast - calibration_error, forecast + calibration_error
                    ]
        stations.append(
            {
                "reference_clocks": reference_clocks,
                "source_orbital_counts": orbital_counts.tolist(),
                "comparisons": panels,
            }
        )
    return {
        "archive_capture_sha256": digest,
        "core_row": 6396870,
        "ports": {"source": SOURCE, "reservoir": RESERVOIR, "witness": WITNESS},
        "starts": SHOTS,
        "seeds": SEEDS,
        "phase_control_radians_per_retained_visit": CONTROL_PHASE,
        "outcome_order": [
            "opening_minus",
            "plus then witness_miss for each scheduled visit",
            "terminal_plus",
            "terminal_minus",
        ],
        "detector_laws": {
            mode: {visits: [p.tolist() for p in pair] for visits, pair in by_visit.items()}
            for mode, by_visit in laws.items()
        },
        "stations": stations,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    payload = json.dumps(measure(), indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(payload)
    elif RECEIPT.read_text() != payload:
        raise SystemExit("Native charged-reference receipt differs")
    print("Signed relocation, same-inventory null and source-phase control verified.")


if __name__ == "__main__":
    main()
