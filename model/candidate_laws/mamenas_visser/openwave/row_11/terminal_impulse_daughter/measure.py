"""Read three signed terminal impulses jointly with the existing daughter instrument."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

import numpy as np

from ...observer_metrology.charge.balance import ROTOR, kick_probabilities
from ...row_24.current_coincidence.measure import bank
from ..advance_history_reconstruction.measure import FAMILY, difference, limits
from ..advance_meter_order.measure import material_from_archive
from ..neutral_helicity_order import measure as prior

HERE = Path(__file__).resolve().parent
HELD, FACE = prior.HELD, prior.FACE
OFFSETS = (-2, 0, 2)
SHIFTS = (-3, 0, 3)
READINGS = tuple(product(SHIFTS, repeat=3))
POLARITIES = (-1, 1)
ARMS = ("coherent", "flag_before_final", "posted_service")
PARENTS = (0, 1)
START = np.array([1, 0, 0])
DRAWS = 2**31
CALIBRATION = 2**28
SEEDS = (114811, 114821)
TOL = 2e-12


def rotor_amplitude(offset, shift):
    coord = np.arange(ROTOR)
    wave = np.exp(2j * np.pi * (offset + shift) * coord / ROTOR) / np.sqrt(ROTOR)
    return np.fft.fft(wave, norm="ortho")


def local_standards():
    """Keep complex transition amplitudes before forming the three-rotor probabilities."""
    sectors = {}
    for polarity in POLARITIES:
        settings = []
        for offset in OFFSETS:
            amplitudes = []
            for change in (-1, 0, 1):
                shift = 3 * change * polarity
                amplitude = rotor_amplitude(offset, shift)
                exact = np.eye(ROTOR)[(offset + shift) % ROTOR]
                np.testing.assert_allclose(abs(amplitude)**2, kick_probabilities(offset, shift), atol=TOL, rtol=0)
                np.testing.assert_allclose(abs(amplitude)**2, exact, atol=TOL, rtol=0)
                indices = [(offset + change) % ROTOR for change in SHIFTS]
                amplitudes.append(amplitude[indices])
            settings.append(np.array(amplitudes))
        sectors[polarity] = np.array(settings)
    return sectors


def rotor_product(standards):
    """Transition amplitudes from each allowed terminal mark word."""
    weights = []
    for word in np.eye(3, dtype=int):
        local = [section[change + 1] for section, change in zip(standards, word - START, strict=True)]
        weights.append(np.einsum("a,b,c->abc", *local).reshape(len(READINGS)))
    return np.array(weights)


def precedents(stock, word, turns, arm):
    state = np.einsum("a,b,c->abc", *stock)
    waves = FACE.run_word(state, word, turns, arm)
    if arm == "posted_service":
        # The posted control enrolls each public word with probability 1/8.
        waves = [wave / math.sqrt(len(FACE.WORDS)) for wave in waves]
    return waves


def joint_law(stock, detector, turns, arm, probe):
    rows = []
    for word in FACE.WORDS:
        waves = precedents(stock, word, turns, arm)
        clean = HELD.record(waves, detector)
        np.testing.assert_allclose(clean[9:], 0, atol=TOL, rtol=0)
        table = np.zeros((len(READINGS), len(clean)))
        rotor_probabilities = abs(probe.T)**2
        table[:, :9] = (rotor_probabilities[:, :, None] * clean[:9].reshape(3, 3)).reshape(len(READINGS), 9)
        np.testing.assert_allclose(table.sum(axis=0), clean, atol=TOL, rtol=0)
        # Apply explicit rotor projections before reading spatial sector and terminal orbital.
        for i in np.flatnonzero(np.max(abs(probe)**2, axis=0) > TOL):
            outputs = []
            for wave in waves:
                output = np.zeros_like(wave)
                for site in range(3):
                    FACE.locate(output, site)[:] = probe[site, i] * FACE.locate(wave, site)
                outputs.append(output)
            np.testing.assert_allclose(HELD.record(outputs, detector), table[i], atol=TOL, rtol=0)
        rows.append(table)
    laws = np.array(rows)
    np.testing.assert_allclose(laws.sum(), 1, atol=TOL, rtol=0)
    return laws


def acquire_calibration(assignment, rng):
    readings = []
    maximum_error = 0.
    for by_site in assignment:
        for local in by_site:
            for expected in local:
                counts = bank(rng, abs(expected)**2, CALIBRATION)
                index = int(abs(expected).argmax())
                assert counts[index] == CALIBRATION
                interval = limits(counts[index], CALIBRATION)
                maximum_error = max(maximum_error, float(1 - interval[0]))
                readings.append(counts.tolist())
    return readings, maximum_error


def parent_bank(material, basis, parent, rng):
    records = []
    admitted = 0
    for source, stock in material:
        tape = bank(rng, abs(basis.conj().T @ stock[3:])**2, DRAWS)
        admitted += int(tape[parent])
        records.append({"source": source, "charged_parent": tape.tolist()})
    return records, admitted


def acquire(material, basis, parent, source, mode, laws, prep, read, polarity):
    initial, admitted = parent_bank(material, basis, parent, prep)
    emission = bank(read, source, admitted)
    counts = np.array([bank(read, laws, int(n)) for n in emission[:, 1, mode]])
    outcomes = counts.sum(axis=0)
    assert outcomes.sum() == emission[:, 1, mode].sum()
    corrected = np.array(READINGS) * polarity // 3
    assert outcomes[:, corrected.sum(axis=1) != 0].sum() == 0
    for site, word in enumerate(np.eye(3, dtype=int)):
        mismatch = np.any(corrected != word - START, axis=1)
        assert outcomes[:, mismatch, 3*site:3*(site+1)].sum() == 0
    far = READINGS.index(tuple(3 * polarity * (np.eye(3, dtype=int)[2] - START)))
    impulse_only = outcomes.sum(axis=-1)
    witness = outcomes[prior.ORDER_WORD, far, 6:9]
    selected = {
        "joint_impulse": limits(impulse_only, admitted).tolist(),
        "site_witness": limits(impulse_only[prior.SITE_WORD, far], admitted).tolist(),
        "orbital_witness": (limits(witness[0], witness.sum()).tolist() if witness.sum() else None),
        "orbital_witness_record": [int(witness[0]), int(witness.sum())],
        "charge_budget_errors": 0,
        "face_events": int(outcomes.sum()),
    }
    tape = {"parent": initial, "admitted": admitted, "neutral": emission.tolist(), "face": counts.tolist()}
    return tape, selected


def summarize(stations):
    lower_orbital = 1.
    lower_impulse_witness = 1.
    upper_axial_impulse = 0.
    upper_flagged_orbital = 0.
    largest_calibration_error = 0.
    face_events = 0
    for station in stations:
        armsets = station["compared"]
        largest_calibration_error = max(largest_calibration_error, station["calibration_error_upper_99"])
        for polarity in POLARITIES:
            key = str(polarity)
            for arm in ARMS:
                for parent in PARENTS:
                    arms = armsets[key][arm][str(parent)]
                    face_events += sum(arm["face_events"] for arm in arms.values())
            upper, lower = (armsets[key]["coherent"]["1"][mode] for mode in prior.MODES)
            impulse_gap = difference(np.array(upper["joint_impulse"]), np.array(lower["joint_impulse"]))
            assert np.all(impulse_gap[..., 0] <= 0) and np.all(impulse_gap[..., 1] >= 0)
            upper_axial_impulse = max(upper_axial_impulse, float(np.max(abs(impulse_gap))))
            orbital_gap = difference(np.array(upper["orbital_witness"]), np.array(lower["orbital_witness"]))
            lower_orbital = min(lower_orbital, float(max(orbital_gap[0], -orbital_gap[1])))
            upper, lower = (armsets[key]["coherent"]["0"][mode] for mode in prior.MODES)
            impulse_witness = difference(np.array(upper["site_witness"]), np.array(lower["site_witness"]))
            lower_impulse_witness = min(lower_impulse_witness, float(max(impulse_witness[0], -impulse_witness[1])))
            upper, lower = (armsets[key]["flag_before_final"]["1"][mode] for mode in prior.MODES)
            orbital_gap = difference(np.array(upper["orbital_witness"]), np.array(lower["orbital_witness"]))
            assert orbital_gap[0] <= 0 <= orbital_gap[1]
            upper_flagged_orbital = max(upper_flagged_orbital, float(np.max(abs(orbital_gap))))
    assert lower_orbital > 0
    assert lower_impulse_witness > 0
    return {
        "coherent_axial_daughter_given_impulse_gap_lower_99": lower_orbital,
        "coherent_axial_signed_impulse_bin_gap_upper_99": upper_axial_impulse,
        "coherent_circular_impulse_witness_gap_lower_99": lower_impulse_witness,
        "flagged_axial_daughter_given_impulse_gap_upper_99": upper_flagged_orbital,
        "single_rotor_calibration_error_upper_99": largest_calibration_error,
        "observed_unbalanced_face_events": 0,
        "recorded_face_events": face_events,
    }


def run():
    archive_bytes = (HELD.HERE / "sources.json.gz").read_bytes()
    levels = json.loads(gzip.decompress(archive_bytes))["levels"]
    (neutral, _), (charged, _) = FACE.references()[0]
    basis = charged[3:]
    turns = {(i, sign): sum(FACE.law.seam_kraus(tuple(FACE.PORTS[p] for p in pair),
                                              np.sqrt(2) if sign < 0 else 0))
             for i, pair in enumerate(FACE.PAIRS) for sign in FACE.SIGNS}
    sources = {mode: prior.source_law(neutral, mode) for mode in prior.MODES}
    np.testing.assert_allclose(sources["upper"], HELD.actual_source("emitted")[3], atol=TOL, rtol=0)
    standards = local_standards()
    effects = {}
    for polarity in POLARITIES:
        probe = rotor_product(standards[polarity])
        for arm in ARMS:
            for parent in PARENTS:
                for mode, index in prior.MODES.items():
                    stock = (np.pad(basis[:, parent], (3, 0)), neutral[:, index], neutral[:, 1])
                    effects[polarity, arm, parent, mode] = joint_law(stock, basis, turns, arm, probe)
            if arm == "posted_service":
                for parent in PARENTS:
                    for mode in prior.MODES:
                        law = effects[polarity, arm, parent, mode]
                        np.testing.assert_allclose(law[:, :, 3:], 0, atol=TOL, rtol=0)
                        assert abs(law[:, READINGS.index((0, 0, 0)), :].sum() - 1) < TOL
        for arm in ARMS:
            for parent in PARENTS:
                upper, lower = (effects[polarity, arm, parent, mode] for mode in prior.MODES)
                if parent == 1:
                    np.testing.assert_allclose(upper.sum(axis=-1), lower.sum(axis=-1), atol=TOL, rtol=0)
    records = {}
    for level, windows in levels.items():
        material = material_from_archive(windows, level)
        stations = []
        for seed in SEEDS:
            prep, read, calibration = map(np.random.default_rng,
                                          np.random.SeedSequence([seed, int(level)]).spawn(3))
            calibrations, error = acquire_calibration(standards.values(), calibration)
            raw = {}
            compared = {}
            for polarity in POLARITIES:
                key = str(polarity)
                raw[key] = {}
                compared[key] = {}
                for arm in ARMS:
                    raw[key][arm] = {}
                    compared[key][arm] = {}
                    for parent in PARENTS:
                        raw[key][arm][str(parent)] = {}
                        compared[key][arm][str(parent)] = {}
                        for mode, index in prior.MODES.items():
                            tape, out = acquire(material, basis, parent, sources[mode], index,
                                                effects[polarity, arm, parent, mode], prep, read, polarity)
                            raw[key][arm][str(parent)][mode] = tape
                            compared[key][arm][str(parent)][mode] = out
            stations.append({"seed": seed, "calibration": calibrations,
                             "calibration_error_upper_99": error, "raw": raw, "compared": compared})
        records[level] = stations
    comparisons = len(POLARITIES) * (3 * len(OFFSETS) + len(ARMS) * len(PARENTS)
                                    * len(prior.MODES) * (len(FACE.WORDS) * len(READINGS) + 2))
    assert len(levels) * len(SEEDS) * comparisons <= FAMILY
    return {
        "usb_excerpt_sha256": sha256(archive_bytes).hexdigest(),
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "family": FAMILY,
        "preparation_shots": DRAWS,
        "calibration_shots": CALIBRATION,
        "contact_words": FACE.WORDS,
        "rotor_offsets": OFFSETS,
        "rotor_shifts": READINGS,
        "levels": records,
        "summary": summarize([station for stations in records.values() for station in stations]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = HELD.encoded(result)
    path = HERE / "records.json.gz"
    if args.write:
        with path.open("xb") as archive:
            archive.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise SystemExit("Terminal impulse and daughter records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
