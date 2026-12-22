"""Test coherent circular-polarization transfer with two charged path pointers."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from model.candidate_laws.interval_echo.openwave.photon_identity.quantum_transfer import (
    measure as maxwell,
)
from model.candidate_laws.interval_echo.openwave.photon_identity.native_emission import (
    measure as native,
)
import numpy as np
from scipy.stats import beta


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "results.json"
SHOTS = 2**49
SEED = 61743
MODES = (1, -1)
BASES = {
    "circular": np.eye(2),
    "X": np.array([[1, 1], [1, -1]]) / np.sqrt(2),
    "Y": np.array([[1, 1j], [1, -1j]]) / np.sqrt(2),
}
ARMS = ("free", "random_quarter_turn", "zero_wait", "source_off")
# Two axes, three arms with a herald, two inputs, the aperture and its sign split,
# and both conditional and per-launch probabilities. Bonferroni requires no independence.
INTERVALS = 2 * 3 * 2 * 2 * 2


def joint_amplitudes(box, wait):
    """All source and receiver readings, before tracing the unobserved field."""
    source = box.paths(0)
    receiver = box.paths(box.n - 1)
    def vertices(paths):
        return {v for path in paths for edge, _ in path for v in box.edges[edge]}
    assert vertices(source).isdisjoint(vertices(receiver))

    # Rotating the free field rotates each ordered source circuit into its successor.
    for j, path in enumerate(source):
        rotated = []
        for edge, sign in path:
            tail, head = box.edges[edge][::sign]
            rotated.append(box.lookup[box.rotate(tail), box.rotate(head)])
        assert rotated == source[(j + 1) % 4]

    directions = {e: box.q[e] * np.exp(-1j * wait * box.freq) for path in source for e, _ in path}
    directions.update({e: box.q[e] for path in receiver for e, _ in path})
    _, levels, coordinates = maxwell.coordinate_bank(directions)
    vacuum = np.zeros(len(levels), complex)
    vacuum[0] = 1
    loops = np.stack([maxwell.drive(vacuum, path, coordinates) for path in source])
    # Each factor 1/4 includes a four-path split and Fourier recombination.
    fourier = np.exp(-1j * np.outer(np.arange(4), maxwell.PHASES)) / 4
    winding = np.exp(1j * np.outer(MODES, maxwell.PHASES))
    turn_characters = np.exp(-0.5j * np.pi * (np.asarray(MODES) - np.arange(4)[:, None]))
    fields = [
        np.einsum("sk,mk,kf->fsm", fourier, winding, data)
        for data in (loops, np.roll(loops, -1, axis=0), np.tile(vacuum, (4, 1)))
    ]
    np.testing.assert_allclose(fields[1], fields[0] * turn_characters, rtol=0, atol=2e-14)
    dimension = len(levels)
    inputs = np.stack(fields, axis=-1).reshape(dimension, -1)
    outputs = np.stack([maxwell.drive(inputs, path, coordinates, reverse=True) for path in receiver])
    # axes: circuit arm, local source pointer, local receiver pointer, circular input, field
    return np.einsum("rk,kfsma->asrmf", fourier, outputs.reshape(4, dimension, 4, 2, 3))


def table(amplitudes, input_vector, analyzer):
    mixing = np.eye(4, dtype=complex)
    mixing[np.ix_([1, 3], [1, 3])] = analyzer.conj()
    output = np.einsum("br,asrmf,m->asbf", mixing, amplitudes, input_vector, optimize=True)
    table_by_arm = np.sum(abs(output)**2, axis=-1)
    np.testing.assert_allclose(table_by_arm.sum(axis=(1, 2)), 1, rtol=0, atol=3e-13)
    return table_by_arm


def binomial_interval(count, trials):
    tail = 0.01 / (2 * INTERVALS)
    lo = beta.ppf(tail, count, trials - count + 1) if count else 0.0
    hi = beta.isf(tail, count + 1, trials - count) if count < trials else 1.0
    return np.array([lo, hi])


def difference(rows, conditional):
    """Difference of receiver port 1 minus port 3 on opposite source settings."""
    estimate, interval = 0., np.zeros(2)
    for row, sign in zip(rows, (1, -1), strict=True):
        herald = row[0]
        trials = herald.sum() if conditional else row.sum()
        estimate += sign * (herald[1] - herald[3]) / trials
        selected = herald[1] + herald[3]
        aperture = binomial_interval(selected, trials)
        signed_split = 2 * binomial_interval(herald[1], selected) - 1
        corners = sign * np.outer(aperture, signed_split)
        interval += [corners.min(), corners.max()]
    return {"estimate": float(estimate), "interval": interval.tolist()}


def enroll(rng, probability):
    return rng.multinomial(SHOTS, probability.ravel() / probability.sum()).reshape(4, 4)


def number_instruments(box, wait):
    """Source path/number amplitudes and remote vacuum/port transfer amplitudes."""
    _, levels, rays, source = maxwell.circuit_bank(box, 0)
    _, _, _, receiver = maxwell.circuit_bank(box, box.n - 1)
    winding = np.exp(1j * np.outer(MODES, maxwell.PHASES))
    fourier = np.exp(-1j * np.outer(np.arange(4), maxwell.PHASES)) / 4
    fields = np.einsum("sk,mk,kf->smf", fourier, winding, rays)
    emitted = (winding @ source).T / 4
    arriving = np.exp(-1j * wait * box.freq)[:, None] * emitted
    return levels, fields, fourier @ receiver.conj() @ arriving


def one_quantum_calibration(box):
    """Separately read one quantum at the source and vacuum after the far circuit."""
    levels, fields, transfer = number_instruments(box, 4)
    weights = []
    for basis in BASES.values():
        for vector in basis:
            field = vector @ fields[0]
            weights.append(np.linalg.norm(field[levels == 1])**2 / np.linalg.norm(field)**2)
    common = (transfer[1, 0] + transfer[3, 1]) / 2
    ideal = np.zeros((4, 2), complex)
    ideal[1, 0] = ideal[3, 1] = common
    assert np.linalg.norm(transfer - ideal, 2) <= 1e-12 * abs(common)
    assert max(weights) - min(weights) < 1e-13
    return {
        "conditional_source_one_quantum": round(weights[0], 13),
        "joint_source_one_receiver_vacuum_matching_polarization_probability": float(f"{abs(common)**2:.12g}"),
        "relative_operator_norm_residual_upper_check": 1e-12,
    }


def measure():
    box = maxwell.Box(4)
    live, idle = joint_amplitudes(box, 4), joint_amplitudes(box, 0)
    prior_path = Path(maxwell.__file__).with_name("results.json")
    archived = json.loads(prior_path.read_text())["boards"][0]
    assert archived["side"] == box.n and archived["cochain_digest"] == box.hash
    prior = next(row for row in archived["two_local_pointers_field_unobserved"] if row["time"] == 4)
    circular_turn_error = 0.
    for i, label in enumerate(("positive", "negative")):
        for analyzer in BASES.values():
            joint = table(live, BASES["circular"][i], analyzer)
            circular_turn_error = max(circular_turn_error, np.max(abs(joint[1] - joint[0])))
        original = table(live, BASES["circular"][i], BASES["circular"])[0]
        np.testing.assert_allclose(original, prior[f"local_joint_for_{label}_winding"], atol=2e-13, rtol=0)
    assert circular_turn_error < 2e-13

    rng = np.random.default_rng(SEED)
    records = {}
    for axis in ("X", "Y"):
        rows = {arm: [] for arm in ARMS}
        probabilities = {arm: [] for arm in ARMS}
        for vector in BASES[axis]:
            free, turned, off = table(live, vector, BASES[axis])
            zero = table(idle, vector, BASES[axis])[0]
            for arm, p in zip(ARMS, (free, (free + turned) / 2, zero, off), strict=True):
                probabilities[arm].append(p)
                rows[arm].append(enroll(rng, p))
        records[axis] = {}
        for arm in ARMS:
            draws = rows[arm]
            assert all(draw.sum() == SHOTS for draw in draws)
            entry = {"all_counts": [row.tolist() for row in draws]}
            joint_probs = [p[0] for p in probabilities[arm]]
            if arm == "source_off":
                assert all(p.sum() < 1e-28 for p in joint_probs)
                assert all(row[0].sum() == 0 for row in draws)
            else:
                scores = [(p[1] - p[3])/p.sum() for p in joint_probs]
                entry["ideal_contrast_given_herald"] = scores[0] - scores[1]
                entry["source_herald_probability"] = [p.sum() for p in joint_probs]
                for key, conditional in (("per_original_launch", False), ("given_herald", True)):
                    entry[key] = difference(draws, conditional)
                if arm == "random_quarter_turn":
                    np.testing.assert_allclose(probabilities[arm][0], probabilities[arm][1], atol=2e-13, rtol=0)
                if arm == "free":
                    assert entry["per_original_launch"]["interval"][0] > 0
            records[axis][arm] = entry
        for key in ("given_herald", "per_original_launch"):
            assert records[axis]["free"][key]["interval"][0] > max(
                records[axis][arm][key]["interval"][1] for arm in ("random_quarter_turn", "zero_wait")
            )

    # The registered seam excludes transmission after a neutral write on uniform material.
    native_blocks = native.certification(native.four_h(native.K))
    source_paths = [Path(maxwell.__file__), Path(native.__file__), prior_path]
    root = HERE.parents[4]
    return {
        "construction": "side-four Wilson–Maxwell box, supplied rotating charge paths, field occupation cap three",
        "wait": 4, "coupling": maxwell.G, "cochain_sha256": box.hash, "seed": SEED,
        "shots_per_input_axis_and_arm": SHOTS,
        "all_counts_axes": ["input sign (+,-)", "source pointer (0,1,2,3)", "receiver pointer (0,+,2,-)"],
        "simultaneous_coverage_at_least": 0.99, "binomial_intervals_in_family": INTERVALS,
        "phase_measurements": records,
        "with_field_number_counters": one_quantum_calibration(box),
        "ideal_circular_input_invariance_under_quarter_turn": True,
        "uniform_native_seam_columns_checked": sum(b["memory_columns"] for b in native_blocks.values()),
        "uniform_native_seam_off_block_entries": sum(b["off_block_nonzero_entries"] for b in native_blocks.values()),
        "inputs_sha256": {str(path.relative_to(root)): sha256(path.read_bytes()).hexdigest() for path in source_paths},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the simulated count receipt")
    args = parser.parse_args()
    result = measure()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    else:
        recorded = json.loads(RECEIPT.read_text())
        for axis, arms in recorded["phase_measurements"].items():
            for arm, data in arms.items():
                for key in ("source_herald_probability", "ideal_contrast_given_herald"):
                    if key in data:
                        live_value = result["phase_measurements"][axis][arm][key]
                        np.testing.assert_allclose(live_value, data[key], atol=1e-13, rtol=0)
                        data[key] = live_value
        assert recorded == result
        print("Verified both polarization axes, all enrolled controls and the native uniform-load seam.")
