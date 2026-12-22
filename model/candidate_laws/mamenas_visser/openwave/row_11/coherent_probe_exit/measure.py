"""Attach a coherent, signed one-mark continuation to the held charged daughter."""

import argparse
import gzip
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path

import numpy as np

from ...row_24.current_coincidence.measure import bank
from ..advance_history_reconstruction.measure import FAMILY, difference, limits, multiply
from ..advance_meter_order.measure import material_from_archive
from ..current_probe_tradeoff import measure as prior
from ..neutral_helicity_order import measure as helicity
from ..terminal_impulse_daughter import measure as impulse

HERE = Path(__file__).resolve().parent
HELD, FACE = prior.HELD, prior.FACE
MID = (7, 8)
PORTS = (0, 7, 8)
SIGNS = FACE.SIGNS
SPARE = np.eye(6)[1]
CLEAR = np.eye(6)[2]
DRAWS = 2**28
CAL = 2**27
SEEDS = (115711, 115721)
ARMS = ("coherent", "copied_middle", "copied_final", "parked")
PAIRS = tuple(combinations(range(3), 2))
TOL = 2e-12
FAR = impulse.READINGS.index((-3, 3, 0))


def pulse(wave, axis, turn):
    return np.moveaxis(np.tensordot(turn, wave, axes=(1, axis)), 0, axis)


def project(wave, sign):
    return (wave + sign * wave.swapaxes(0, 1)) / 2


def terminal(wave):
    counts = np.array([np.square(abs(FACE.locate(wave, port))).sum() for port in range(3)])
    np.testing.assert_allclose(counts.sum(), np.square(abs(wave)).sum(), atol=TOL, rtol=0)
    np.testing.assert_allclose(counts[2], 0, atol=TOL, rtol=0)
    return counts


def ideal_law(daughter, first_turn, middle_turn, arm):
    result = np.empty((2, 2, 2, 3))
    for i, first in enumerate(SIGNS):
        mark = first_turn[first] @ daughter
        blank = first_turn[first] @ CLEAR
        overlap = np.vdot(middle_turn @ blank, blank) * np.vdot(mark, middle_turn @ mark)
        for j, middle in enumerate(SIGNS):
            for k, last in enumerate(SIGNS):
                if arm == "copied_final":
                    each = (1 + first * middle * last * overlap.real) / 16
                    result[i, j, k] = (each, each, 0)
                else:
                    available = overlap.imag if arm == "coherent" else 0.
                    right = (1 - first * middle * last * available) / 16
                    result[i, j, k] = (1/8 - right, right, 0)
    return result


def instrument(daughter, first_turn, components, arm):
    """Apply formed one-mark material, both native sign branches and the actual probe."""
    middle_turn = sum(components)
    ideal = ideal_law(daughter, first_turn, middle_turn, arm)
    initial = np.einsum("i,j,k->ijk", daughter, CLEAR, SPARE)
    rows = []
    for first in SIGNS:
        retained = pulse(pulse(project(initial, first), 0, first_turn[first]), 1, first_turn[first])
        by_pointer = []
        for mid_index, middle in enumerate(SIGNS):
            if arm == "copied_middle":
                drive = components[mid_index]
                spare = components[0]
            elif arm == "parked":
                drive = (FACE.law.SECTORS[0] + middle * FACE.law.SECTORS[1]) / np.sqrt(2)
                spare = FACE.law.SECTORS[0]
            else:
                drive = (components[0] + middle * components[1]) / np.sqrt(2)
                spare = components[0]
            wave = pulse(pulse(retained, 1, drive), 2, spare)
            native = [pulse(pulse(project(wave, last), 0, first_turn[last]), 1, first_turn[last])
                      for last in SIGNS]
            if arm == "copied_final":
                by_pointer.append([terminal(a) for a in native])
                continue
            erased = [pulse(pulse(a, 0, first_turn[last].conj().T), 1, first_turn[last].conj().T)
                      for a, last in zip(native, SIGNS, strict=True)]
            by_pointer.append([terminal((erased[0] + 1j * last * erased[1]) / np.sqrt(2))
                               for last in SIGNS])
        rows.append(by_pointer)
    observed = np.array(rows)
    np.testing.assert_allclose(observed, ideal, atol=TOL, rtol=0)
    np.testing.assert_allclose(observed.sum(axis=(1, 2, 3)), [.5, .5], atol=TOL, rtol=0)
    np.testing.assert_allclose(observed[..., 1].sum(), .5, atol=TOL, rtol=0)
    if arm != "copied_final":
        np.testing.assert_allclose(observed.sum(axis=-1), .125, atol=TOL, rtol=0)
    return observed


def positive_probability(value, rng):
    p = (1 + float(value)) / 2
    counts = bank(rng, [p, 1-p], CAL)
    confidence = 2 * limits(counts[0], CAL) - 1
    assert confidence[0] - TOL <= value <= confidence[1] + TOL
    return counts.tolist(), confidence


def standards(first_turn, middle_turn, basis, rng):
    axes = np.eye(3)
    calibration = []
    forecast = []
    for first in SIGNS:
        turn = first_turn[first]
        blank = turn @ CLEAR
        clear_counts, clear_interval = positive_probability(np.vdot(middle_turn @ blank, blank).real, rng)
        operator = turn[3:, 3:].conj().T @ middle_turn[3:, 3:] @ turn[3:, 3:]
        known = []
        responses = []
        for i, j in PAIRS:
            ray = (axes[i] + 1j * axes[j]) / np.sqrt(2)
            counts, interval = positive_probability(np.vdot(ray, operator @ ray).imag, rng)
            known.append(counts)
            responses.append(interval)
        joined = []
        for daughter in basis.T:
            weights = [2 * (daughter[i].conj() * daughter[j]).imag for i, j in PAIRS]
            orbital = sum(multiply(response, np.array([weight, weight]))
                          for weight, response in zip(weights, responses, strict=True))
            joined.append(multiply(clear_interval, orbital))
        calibration.append({"clear_overlap_ramsey": clear_counts, "geometric_pair_ramsey": known})
        forecast.append(joined)
    return calibration, np.array(forecast)


def conditional_probe(cohort, law, rotor, rng):
    effects = law[..., None] * np.square(abs(rotor))
    tube = np.array([bank(rng, p, int(n)) for p, n in zip(effects, cohort, strict=True)])
    moved = tube[..., FAR].sum(axis=-1)
    population = tube.sum(axis=(-1, -2))
    assert np.array_equal(population.sum(axis=(1, 2, 3)), cohort)
    assert np.array_equal(moved, tube[..., 1, :].sum(axis=-1))
    confidence = limits(moved, population)
    expected = law[..., 1] / law.sum(axis=-1)
    assert np.all(confidence[..., 0] - TOL <= expected)
    assert np.all(expected <= confidence[..., 1] + TOL)
    return tube, confidence


def overlap(left, right):
    assert np.all(left[..., 0] <= right[..., 1] + TOL)
    assert np.all(right[..., 0] <= left[..., 1] + TOL)


def report(stations):
    min_gap = 1.
    max_control_gap = 0.
    all_moved = 0
    for station in stations:
        forecast = np.array(station["overlap_intervals_99"]).transpose(1, 0, 2)
        for arms in station["observations"].values():
            for arm, bank_row in arms.items():
                observed = np.array(bank_row["conditional_collection_intervals_99"])
                # Different coherent signs can reverse the ordering of the extremes.
                for i, first in enumerate(SIGNS):
                    for j, middle in enumerate(SIGNS):
                        for k, last in enumerate(SIGNS):
                            outcome = observed[:, i, j, k]
                            if arm == "coherent":
                                factor = -first * middle * last / 2
                                predicted = .5 + multiply(forecast[:, i], np.array([factor, factor]))
                                overlap(predicted, outcome)
                            else:
                                overlap(outcome, np.array([.5, .5]))
                            for a, b in ((0, 1), (1, 2)):
                                gap = difference(outcome[a], outcome[b])
                                if arm == "coherent":
                                    min_gap = min(min_gap, float(max(gap[0], -gap[1])))
                                else:
                                    assert gap[0] <= 0 <= gap[1]
                                    max_control_gap = max(max_control_gap, float(abs(gap).max()))
                all_moved += int(np.array(bank_row["probe"])[..., FAR].sum())
    assert min_gap > 0
    return {"same_sign_coherent_adjacent_gap_lower_99": min_gap,
            "same_sign_control_adjacent_gap_upper_99": max_control_gap,
            "recorded_collections": all_moved}


def run():
    archive = (HELD.HERE / "sources.json.gz").read_bytes()
    levels = json.loads(gzip.decompress(archive))["levels"]
    (neutral, _), (charged, _) = FACE.references()[0]
    basis = charged[3:]
    face_turns = {(i, sign): sum(FACE.law.seam_kraus(tuple(FACE.PORTS[port] for port in pair),
                                                   math.sqrt(2) if sign < 0 else 0))
                  for i, pair in enumerate(FACE.PAIRS) for sign in SIGNS}
    components = FACE.law.seam_kraus(MID, math.sqrt(2))
    first_turn = prior.final_turns()
    for turn in [*first_turn.values(), sum(components)]:
        np.testing.assert_allclose(turn.imag, 0, atol=TOL, rtol=0)
        np.testing.assert_allclose(turn.conj().T @ turn, np.eye(6), atol=TOL, rtol=0)
    probe_laws = {arm: np.array([instrument(ray, first_turn, components, arm) for ray in charged.T])
                  for arm in ARMS}
    rotor = impulse.rotor_product(impulse.local_standards()[1])
    sources = {}
    face = {}
    for mode, index in helicity.MODES.items():
        sources[mode] = helicity.source_law(neutral, mode)
        stocks = (charged[:, 1], neutral[:, index], neutral[:, 1])
        face[mode] = impulse.joint_law(stocks, basis, face_turns, "coherent", rotor)
    np.testing.assert_allclose(sources["upper"], HELD.actual_source("emitted")[3], atol=TOL, rtol=0)
    records = {}
    for level, windows in levels.items():
        material = material_from_archive(windows, level)
        stations = []
        for seed in SEEDS:
            prep, read, cal = map(np.random.default_rng, np.random.SeedSequence([seed, int(level)]).spawn(3))
            calibration, forecast = standards(first_turn, sum(components), basis, cal)
            observations = {}
            for mode, index in helicity.MODES.items():
                arms = {}
                for arm in ARMS:
                    upstream, enrolled = prior.face_cohort(material, basis, sources[mode], index,
                                                           face[mode], prep, read)
                    tape, intervals = conditional_probe(enrolled, probe_laws[arm], rotor, read)
                    arms[arm] = {"held_face": upstream, "probe": tape.tolist(),
                                 "conditional_collection_intervals_99": intervals.tolist()}
                observations[mode] = arms
            stations.append({"seed": seed, "calibration": calibration,
                             "overlap_intervals_99": forecast.tolist(), "observations": observations})
        records[level] = stations
    assert len(levels) * len(SEEDS) * (8 + len(helicity.MODES) * len(ARMS) * 3 * 8) <= FAMILY
    return {"donor_excerpt_sha256": sha256(archive).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "ports": PORTS, "pointer_signs": SIGNS, "impulse_bins": impulse.READINGS,
            "calibration_draws": CAL, "family": FAMILY,
            "levels": records, "summary": report([station for stations in records.values() for station in stations])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = HELD.encoded(result)
    location = HERE / "records.json.gz"
    if args.write:
        with location.open("xb") as archive:
            archive.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(location.read_bytes()) != data:
        raise SystemExit("Coherent charged probe exit records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
