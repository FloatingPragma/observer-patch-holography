"""Test downstream retention of a held daughter tag under registered native service."""

import argparse
import gzip
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path

import numpy as np

from ...row_24.current_coincidence.measure import bank
from ..advance_history_reconstruction.measure import FAMILY, contains, difference, limits
from ..advance_meter_order.measure import material_from_archive
from ..current_probe_tradeoff import measure as source
from ..neutral_helicity_order import measure as helicity
from ..terminal_impulse_daughter import measure as impulse

HERE = Path(__file__).resolve().parent
HELD, FACE = helicity.HELD, helicity.FACE
SEEDS = (116309, 116321)
EDGES = tuple(sorted(edge for edge in FACE.law.LABELLING if 0 in edge))
BLOCK = 64
BLOCKS = 4
WORDS = 8
CAL = 2**24
EXPOSURES = 8
FLOOR = .005
TOL = 2e-12
OBSERVED_PAIRS = tuple(combinations(range(3), 2))
ARMS = ("parked", "one_seam", "hidden", "recorded")
ZERO_IMPULSE = impulse.READINGS.index((0, 0, 0))


def ray_projector(ray):
    return np.outer(ray, ray.conj())


def registered_turns():
    matrices = []
    blank = FACE.law.SECTORS[0] / 3
    for edge in EDGES:
        operators = FACE.law.seam_kraus(edge, math.sqrt(2))
        for symbol, support in enumerate(FACE.law.SECTORS):
            np.testing.assert_allclose(operators[symbol], support @ operators[symbol] @ support,
                                       atol=TOL, rtol=0)
            np.testing.assert_allclose(operators[symbol].conj().T @ operators[symbol], support,
                                       atol=TOL, rtol=0)
        np.testing.assert_allclose(FACE.law.channel(operators, blank), blank, atol=TOL, rtol=0)
        matrices.append(operators[1][3:, 3:])
    return np.array(matrices)


def scheduled(words, turns):
    current = np.eye(3)
    for index in words:
        current = turns[index] @ current
    return current


def frame_for(station):
    if station == 0:
        return np.eye(3)
    tilted = np.array([[3, -4, 0], [4, 3, 0], [0, 0, 5]]) / 5
    turn = np.array([[5, 0, 0], [0, 4, -3], [0, 3, 4]]) / 5
    return tilted @ np.diag([1, 1j, -1]) @ turn


def reference_frame(frame):
    rays = list(frame.T)
    directions = np.zeros((8, 15))
    directions[0, :3] = np.array([1, -1, 0]) / np.sqrt(2)
    directions[1, :3] = np.array([1, 1, -2]) / np.sqrt(6)
    row = 2
    for a, b in OBSERVED_PAIRS:
        for phase in (1, 1j):
            index = len(rays)
            rays.extend([(frame[:, a] + sign * phase * frame[:, b]) / np.sqrt(2) for sign in (1, -1)])
            directions[row, index:index+2] = np.array([1, -1]) / np.sqrt(2)
            row += 1
    projectors = np.array([ray_projector(ray).ravel() for ray in rays])
    hermitians = directions @ projectors
    np.testing.assert_allclose(hermitians @ hermitians.conj().T, np.eye(8), atol=TOL, rtol=0)
    np.testing.assert_allclose(hermitians @ np.eye(3).ravel(), 0, atol=TOL, rtol=0)
    return projectors, directions, hermitians


def calibration(block, frame, rng):
    projectors, directions, hermitians = reference_frame(frame)
    probabilities = (projectors.conj() @ block @ projectors.T).real.clip(0, 1)
    hits = rng.binomial(CAL, probabilities)
    estimates = hits / CAL
    intervals = limits(hits, CAL)
    contains(intervals, probabilities)
    propagated = abs(directions) @ abs(intervals - estimates[..., None]).max(axis=-1) @ abs(directions).T
    measured = directions @ estimates @ directions.T
    exact = (hermitians.conj() @ block @ hermitians.T).real
    assert np.all(abs(exact - measured) <= propagated + TOL)
    norm = float(np.linalg.norm(measured, ord=2))
    error = float(np.linalg.norm(propagated, ord="fro"))
    eta = norm + error
    assert np.linalg.norm(exact, ord=2) <= eta + TOL
    upper = 2 / np.sqrt(3) * eta**BLOCKS
    assert upper < FLOOR
    return {"yes_counts": hits.tolist(), "attempts": CAL, "norm_estimate": norm,
            "norm_error_upper_99": error, "block_norm_upper_99": eta,
            "every_event_gap_upper_99": upper}


def face_setup(basis, neutral, charged, rotor):
    turns = {(i, sign): sum(FACE.law.seam_kraus(tuple(FACE.PORTS[port] for port in pair),
                                              math.sqrt(2) if sign < 0 else 0))
             for i, pair in enumerate(FACE.PAIRS) for sign in FACE.SIGNS}
    preparations = {}
    transfer = impulse.READINGS.index((-3, 0, 3))
    for mode, index in helicity.MODES.items():
        neutral_law = helicity.source_law(neutral, mode)
        stocks = (charged[:, 1], neutral[:, index], neutral[:, 1])
        direct = impulse.joint_law(stocks, basis, turns, "coherent", rotor)
        # The copy kept by the first observer is the actual rank-one face read.
        waves = impulse.precedents(stocks, FACE.WORDS[helicity.ORDER_WORD], turns, "coherent")
        for label, ray in enumerate(basis.T):
            reduced = sum(ray_projector(wave.reshape(-1))
                          for wave in (FACE.locate(branch, 2) for branch in waves))
            projected = np.kron(np.eye(reduced.shape[0] // 3), ray_projector(ray))
            selected = projected @ reduced @ projected
            np.testing.assert_allclose(selected, np.kron(
                np.einsum("aibj,ji->ab", selected.reshape(-1, 3, selected.shape[0]//3, 3), np.eye(3)),
                ray_projector(ray)), atol=TOL, rtol=0)
            np.testing.assert_allclose(np.trace(selected), direct[helicity.ORDER_WORD, transfer, 6 + label],
                                       atol=TOL, rtol=0)
        preparations[mode] = (neutral_law, direct)
    np.testing.assert_allclose(preparations["upper"][0], HELD.actual_source("emitted")[3], atol=TOL, rtol=0)
    return preparations


def probabilities(operation, basis, detector):
    inputs = np.array([ray_projector(ray).ravel() for ray in basis.T])
    read = np.array([ray_projector(ray).ravel() for ray in detector.T])
    return (inputs @ operation.T @ read.conj().T).real


def phase_law(turn):
    return np.kron(turn, turn.conj())


def stationary_receiver(rotor):
    law = np.zeros((3, len(impulse.READINGS)))
    law[0] = abs(rotor[0])**2
    expected = law.copy()
    expected[:] = 0.
    expected[0, ZERO_IMPULSE] = 1.
    np.testing.assert_allclose(law, expected, atol=TOL, rtol=0)
    return law


def count(rng, sizes, detectors, receiver):
    laws = receiver[None, :, :, None] * detectors[:, None, None, :]
    measured = np.array([bank(rng, law, int(n)) for law, n in zip(laws, sizes, strict=True)])
    np.testing.assert_array_equal(measured[:, 0, ZERO_IMPULSE, :].sum(axis=1), sizes)
    np.testing.assert_array_equal(measured.sum(axis=(1, 2, 3)), sizes)
    return measured


def readings(admitted, basis, frame, rng, words, turns, releases, receiver):
    allocations = np.array([bank(rng, np.ones(len(ARMS))/len(ARMS), int(n)) for n in admitted])
    detectors = {
        "parked": probabilities(np.eye(9), basis, basis),
        "one_seam": probabilities(releases["one_seam"], basis, basis),
        "hidden": probabilities(releases["hidden"], basis, basis @ frame),
    }
    np.testing.assert_allclose(detectors["one_seam"], np.eye(3), atol=TOL, rtol=0)
    tapes = {arm: count(rng, allocations[:, ARMS.index(arm)], law, receiver)
             for arm, law in detectors.items()}
    by_word = np.array([bank(rng, np.ones(WORDS)/WORDS, int(n)) for n in allocations[:, -1]])
    saved = []
    for i, word in enumerate(words):
        turn = scheduled(word, turns)
        law = probabilities(phase_law(turn), basis, turn @ basis)
        np.testing.assert_allclose(law, np.eye(3), atol=TOL, rtol=0)
        saved.append(count(rng, by_word[:, i], law, receiver))
    tapes["recorded"] = np.sum(saved, axis=0)
    assert sum(int(tape.sum()) for tape in tapes.values()) == int(admitted.sum())
    return tapes, np.array(saved)


def comparison(tapes, forecast):
    hidden_gap = 0.
    anchor_gap = 1.
    minimum_attempts = math.inf
    all_intervals = {}
    for arm, tape in tapes.items():
        hits = tape[:, 0, ZERO_IMPULSE, :]
        attempts = hits.sum(axis=1)
        minimum_attempts = min(minimum_attempts, int(attempts.min()))
        intervals = limits(hits, attempts[:, None])
        all_intervals[arm] = intervals.tolist()
        for a, b in OBSERVED_PAIRS:
            gap = difference(intervals[a], intervals[b])
            if arm == "hidden":
                assert np.all((gap[..., 0] <= forecast) & (gap[..., 1] >= -forecast))
                hidden_gap = max(hidden_gap, float(abs(gap).max()))
            else:
                anchor_gap = min(anchor_gap, float(gap[a, 0]), -float(gap[b, 1]))
    assert hidden_gap < FLOOR and anchor_gap > .99, (hidden_gap, anchor_gap, minimum_attempts)
    return all_intervals, hidden_gap, anchor_gap, minimum_attempts


def run():
    archive = (HELD.HERE / "sources.json.gz").read_bytes()
    levels = json.loads(gzip.decompress(archive))["levels"]
    (neutral, _), (charged, _) = FACE.references()[0]
    basis = charged[3:]
    turns = registered_turns()
    native = np.mean([phase_law(turn) for turn in turns], axis=0)
    block = np.linalg.matrix_power(native, BLOCK)
    releases = {"hidden": np.linalg.matrix_power(block, BLOCKS),
                "one_seam": phase_law(np.linalg.matrix_power(turns[0], BLOCK*BLOCKS))}
    rotor = impulse.rotor_product(impulse.local_standards()[1])
    receiver = stationary_receiver(rotor)
    setups = face_setup(basis, neutral, charged, rotor)
    records = {}
    summaries = []
    for level, windows in levels.items():
        material = material_from_archive(windows, level)
        stations = []
        for station, seed in enumerate(SEEDS):
            cal, book, prep, read = map(np.random.default_rng,
                                      np.random.SeedSequence([seed, int(level)]).spawn(4))
            frame = frame_for(station)
            calibration_result = calibration(block, frame, cal)
            words = book.integers(len(turns), size=(WORDS, BLOCK*BLOCKS))
            rows = {}
            for mode, (arrival, arrival_face) in setups.items():
                cohorts = [source.face_cohort(material, basis, arrival, helicity.MODES[mode],
                                              arrival_face, prep, read) for _ in range(EXPOSURES)]
                upstream = [records for records, _ in cohorts]
                admitted = np.sum([counts for _, counts in cohorts], axis=0)
                tapes, saved = readings(admitted, basis, frame, read, words, turns, releases, receiver)
                intervals, raw, recovered, n = comparison(tapes, calibration_result["every_event_gap_upper_99"])
                rows[mode] = {"held_face": upstream, "receiving_counts": {a: t.tolist() for a, t in tapes.items()},
                              "recorded_by_word": saved.tolist(), "detector_intervals_99": intervals}
                summaries.append((calibration_result["every_event_gap_upper_99"], raw, recovered, n,
                                  int(admitted.sum()), calibration_result["block_norm_upper_99"]))
            stations.append({"seed": seed, "calibration": calibration_result,
                             "retained_sequence_words": words.tolist(), "observations": rows})
        records[level] = stations
    assert len(levels) * len(SEEDS) * (15**2 + len(setups) * len(ARMS) * 9) <= FAMILY
    summary = {"any_terminal_event_gap_upper_99": max(s[0] for s in summaries),
               "fixed_reader_gap_upper_99": max(s[1] for s in summaries),
               "parked_one_seam_recorded_control_gap_lower_99": min(s[2] for s in summaries),
               "minimum_arm_label_count": min(s[3] for s in summaries),
               "total_admitted_one_mark_no_later_impulse": sum(s[4] for s in summaries),
               "block_contraction_upper_99": max(s[5] for s in summaries)}
    return {"donor_excerpt_sha256": sha256(archive).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "seams": EDGES, "block_length": BLOCK, "blocks": BLOCKS, "impulse_bins": impulse.READINGS,
            "arms": ARMS, "family": FAMILY, "levels": records, "summary": summary}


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
        raise SystemExit("Native-service memory records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
