"""Read arriving charge on the retained face with all seven orbital settings."""

import argparse
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from ...row_24.current_coincidence import coherent_arrival as face
from ...row_24.current_coincidence.single_contact import receivers

HERE = Path(__file__).resolve().parent
TOL = 1e-12
SHOTS = 2**24
SEEDS = (110371, 110379)
MODES = ("lower", "axial", "upper")
SETTINGS = ("sites", "01 X", "01 Y", "12 X", "12 Y", "02 X", "02 Y")
PAIRS = ((0, 2), (0, 1), (1, 2))


def arrival_law(tape):
    """Keep signs and orbital outcomes at the receiver; collapse other locations."""
    arrival = tape[..., 2, :].reshape(len(SETTINGS), -1)
    return np.column_stack((tape[..., :2, :].sum(axis=(1, 2, 3)), arrival))


def variation(a, b):
    return abs(a - b).sum(axis=-1) / 2


def update(summary, name, value):
    summary[name] = max(summary.get(name, 0), float(value))


def acquired(rng, probability, error):
    """Quantize at 1e-12 solely for deterministic count-sampler portability."""
    assert probability.min() >= 0
    weights = np.rint(probability * 10**12).astype(np.int64)
    weights.flat[weights.argmax()] += 10**12 - weights.sum()
    counts = rng.multinomial(SHOTS, weights.ravel() / 10**12).reshape(probability.shape)
    assert counts.sum() == SHOTS
    assert np.max(abs(counts / SHOTS - probability)) < error
    return counts


def run():
    archive = (face.sphere.HERE / "formation.json.gz").read_bytes()
    assert sha256(archive).hexdigest() == face.FORMATION
    turns = {
        (tick, sign): sum(face.law.seam_kraus(tuple(face.PORTS[p] for p in pair),
                                            math.sqrt(2) if sign < 0 else 0))
        for tick, pair in enumerate(face.PAIRS) for sign in face.SIGNS
    }
    for turn in turns.values():
        assert np.max(abs(turn.imag)) < TOL
        np.testing.assert_allclose(turn.conj().T @ turn, np.eye(6), atol=TOL, rtol=0)
    (neutral, _), _ = face.references()[0]
    np.testing.assert_allclose(neutral[:, 0], neutral[:, 2].conj(), atol=TOL, rtol=0)
    bases = tuple(receivers())
    real_settings = [j for j, basis in enumerate(bases) if np.max(abs(basis.imag)) == 0]
    calibration = np.stack([abs(b.conj().T @ np.array([1, 1j, 0]) / math.sqrt(2))**2 for b in bases])
    opposite = np.stack([abs(b.conj().T @ np.array([1, -1j, 0]) / math.sqrt(2))**2 for b in bases])
    assert np.max(variation(calibration, opposite)) > 1 - TOL
    assert np.max(variation(calibration[real_settings], opposite[real_settings])) < TOL
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    components = 2**20
    error = math.sqrt(math.log(2 * components / .01) / (2 * SHOTS)) + TOL
    standards = [[acquired(rng, p, error).tolist() for p in calibration]
                 + [acquired(rng, p, error).tolist() for p in opposite] for rng in labs]
    rows = []
    summary = {arm: {} for arm in face.ARMS}
    witness = {"computed_gap": 0.}
    for level, region in json.loads(gzip.decompress(archive))["levels"].items():
        for cell in region["cells"]:
            if sum(face.sphere.clock.rest.sphere.first_word(cell)) != 1:
                continue
            port, _, source = face.recovered(cell)
            row = {"source": [level, cell["cell"], port], "arms": {}}
            for arm in face.ARMS:
                laws = []
                for incident in neutral.T:
                    stocks = (source[0], incident, neutral[:, 1])
                    start = np.einsum("a,b,c->abc", *stocks)
                    waves = [face.run_word(start, word, turns, arm) for word in face.WORDS]
                    tape = np.array([[face.read(branch, basis) for branch in waves] for basis in bases])
                    if arm == "posted_service":
                        tape /= len(face.WORDS)
                    else:
                        # Rebuild the effects from product paths as an independent calculation.
                        reference = [tuple(face.paths(stocks, word, turns, arm)) for word in face.WORDS]
                        for basis, measured in zip(bases, tape, strict=True):
                            np.testing.assert_allclose(np.array([face.read(branch, basis) for branch in reference]),
                                                       measured, atol=TOL, rtol=0)
                    np.testing.assert_allclose(tape.sum(axis=(1, 2, 3)), 1, atol=TOL, rtol=0)
                    laws.append(tape)
                arrival = np.array([arrival_law(tape) for tape in laws])
                grade = summary[arm]
                for a, b in PAIRS:
                    update(grade, f"per_start_tv_{MODES[a]}_{MODES[b]}", np.max(variation(arrival[a], arrival[b])))
                update(grade, "circular_all_locations_tv", np.max(variation(laws[0].reshape(7, -1),
                                                                           laws[2].reshape(7, -1))))
                assert np.max(variation(arrival[0, real_settings], arrival[2, real_settings])) < TOL
                update(grade, "best_balanced_three_mode_accuracy", arrival.max(axis=0).sum(axis=-1).max() / 3)
                update(grade, "arrivals_per_start", arrival[..., 1:].sum(axis=-1).max())
                update(grade, "axial_three_plus_arrival", laws[1][0, 0, 2].sum())
                stations = np.array([[[acquired(rng, p, error) for p in tape]
                                      for tape in laws] for rng in labs])
                row["arms"][arm] = {"law": [tape.round(13).tolist() for tape in laws],
                                    "stations": stations.tolist()}
                if arm == "coherent":
                    difference = laws[0][:, :, 2] - laws[2][:, :, 2]
                    setting, word, outcome = np.unravel_index(abs(difference).argmax(), difference.shape)
                    gap = float(difference[setting, word, outcome])
                    if abs(gap) > abs(witness["computed_gap"]):
                        observed = stations[:, [0, 2], setting, word, 2, outcome]
                        witness = {"source": row["source"], "setting": SETTINGS[setting],
                                   "signs": face.WORDS[word], "orbital_outcome": int(outcome),
                                   "counts_lower_upper": observed.tolist(), "computed_gap": round(gap, 13),
                                   "observed_gap_lower_99": min(abs(observed[:, 0] - observed[:, 1])) / SHOTS - 2 * error}
            rows.append(row)
    assert len(rows) == 18
    assert 2 * len(rows) * len(face.ARMS) * len(MODES) * len(SETTINGS) * 8 * 9 + 2 * 2 * 7 * 3 < components
    assert summary["coherent"]["axial_three_plus_arrival"] > summary["flag_before_final"]["axial_three_plus_arrival"]
    assert summary["posted_service"]["arrivals_per_start"] < TOL
    assert witness["observed_gap_lower_99"] > 0
    report = {arm: {k: round(v, 12) for k, v in data.items()} for arm, data in summary.items()}
    return {"formation_sha256": face.FORMATION, "seeds": SEEDS, "starts_per_bank": SHOTS,
            "max_count_frequency_error_99": error, "words": face.WORDS, "ports": face.PORTS,
            "settings": SETTINGS, "incident_standards": MODES, "phase_standard_counts": standards,
            "summary": report, "circular_contrast_witness": witness, "donors": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    path = HERE / "records.json.gz"
    args = parser.parse_args()
    result = run()
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        path.write_bytes(gzip.compress(data, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise SystemExit("Arriving daughter records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
