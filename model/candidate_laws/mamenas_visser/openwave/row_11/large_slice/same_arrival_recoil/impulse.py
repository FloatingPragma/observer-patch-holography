"""Compare the oriented phase of one charge at a two-port level-202 arrival."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ....clock_readout import histogram, signed_error
from ..lepton_search.composed_clock import phase_calibration
from ..recoil_search import measure as recoil


SEEDS = (620943, 620951)
SHOTS = 2**23
FAMILY = 2**20
TOL = 3e-12
SETTINGS = (
    ("active", "active", 3, False),
    ("parked", "parked", 3, False),
    ("pre_kick_copy", "address_copied", 3, False),
    ("arrival_copy", "active", 3, True),
    ("closing_contact", "active", 4, False),
)
OUTCOMES = ("outside_aperture", "positive_quadrature", "negative_quadrature")


def norm2(amplitude):
    return np.sum(abs(amplitude)**2, axis=(-3, -2, -1))


def phase_probabilities(wave, copied=False):
    b, c = recoil.arrival_components(wave)
    miss = norm2(wave[..., 3:, :3, :3])
    if copied:
        midpoint = (norm2(b) + norm2(c)) / 2
        return np.stack((miss, midpoint, midpoint), axis=-1)
    return np.stack((miss, norm2(b - 1j*c) / 2, norm2(b + 1j*c) / 2), axis=-1)


def compared(waves, *, copied, stop):
    data = []
    for word, branches in zip(product((1, -1), repeat=stop), waves, strict=True):
        if stop == 4:
            # The completed B/C comparison selects a swap eigenspace. Its
            # equal endpoint turns preserve that eigenspace on both sectors.
            for branch in branches:
                b, c = recoil.arrival_components(branch)
                np.testing.assert_allclose(b, word[-1]*c, atol=TOL, rtol=0)
        data.append(sum(phase_probabilities(branch, copied) for branch in branches))
    probabilities = np.stack(data, axis=2)
    np.testing.assert_allclose(probabilities.sum(axis=(2, 3)), 1, atol=TOL, rtol=0)
    return probabilities


def reference(readers, rng):
    at_b = np.einsum("a,b,c->abc", readers[0][:, 0], readers[1][:, 3], readers[2][:, 0])
    at_c = at_b.swapaxes(-1, -2)
    result = []
    for copied in (False, True):
        for sign in (1, -1):
            standard = (at_b + 1j*sign*at_c) / np.sqrt(2)
            law = phase_probabilities(standard, copied)
            expected = [0, .5, .5] if copied else ([0, 1, 0] if sign == 1 else [0, 0, 1])
            np.testing.assert_allclose(law, expected, atol=TOL, rtol=0)
            result.append(histogram(rng, law, SHOTS)["draws"])
    return result


def counted(rng, probabilities, admission):
    draws = np.array([
        [histogram(rng, np.r_[1-a, a*row.ravel()], SHOTS)["draws"]
         for row, a in zip(kick, admission, strict=True)]
        for kick in probabilities
    ])
    assert np.all(draws.sum(axis=-1) == SHOTS)
    return draws.tolist()


def contrast_result(contrast, error):
    same_sign = np.sign(contrast[:, 0]) == np.sign(contrast[:, 1])
    common = np.where(same_sign, abs(contrast).min(axis=1), 0)
    lower = np.maximum(0, common - error)
    if lower.ndim == 3:
        lower = lower.max(axis=-1)
    return {
        "path_line_pairs_resolved_by_both": int(np.count_nonzero(lower)),
        "max_joint_lower_99": float(lower.max()),
        "max_upper_99": float(abs(contrast).max() + error),
    }


def contrast_summary(measurements):
    result, orientations = {}, {}
    families = (("enrolled", 0, 2), ("held", 3, 4))
    error = signed_error(SHOTS, FAMILY)
    for label, _, stop, _ in SETTINGS:
        banks = np.array([[station["counts"][label] for station in row["stations"]]
                          for row in measurements])[..., 1:]
        banks = banks.reshape(*banks.shape[:-1], 2**stop, len(OUTCOMES))
        orientation = (banks[..., 1] - banks[..., 2]) / SHOTS
        orientations[label] = orientation
        comparisons = {}
        for name, left, right in families:
            for key, read in (("retained", orientation), ("pooled", orientation.sum(axis=-1))):
                comparisons[f"{key}_{name}"] = contrast_result(read[:, :, right] - read[:, :, left],
                                                               2*error)
        result[label] = comparisons
    change = orientations["active"] - orientations["parked"]
    result["active_minus_parked"] = {
        f"retained_{name}": contrast_result(change[:, :, right] - change[:, :, left], 4*error)
        for name, left, right in families
    }
    return result


def run(records, topology):
    source, paths, skipped = recoil.archived_paths(records, topology)
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    phase_references = [recoil.reference(rng) for rng in rngs]
    measurements = []
    for path, cases, marked in paths:
        drives = tuple(recoil.held.sim.rotation(*case) for case in cases)
        calibrations = [phase_calibration((drives[0], drives[0], drives[1]), rng) for rng in rngs]
        readers = calibrations[0][0]
        admission = abs(readers[0][:, 3:].conj().T @ marked)**2
        active_waves = tuple(recoil.terminal_waves(readers, drives, "active", stop=3))
        probabilities = {}
        for label, arm, stop, copied in SETTINGS:
            waves = active_waves if arm == "active" and stop == 3 else recoil.terminal_waves(
                readers, drives, arm, stop=stop)
            probabilities[label] = compared(waves, copied=copied, stop=stop)
        for label in ("arrival_copy", "closing_contact"):
            bank = probabilities[label]
            np.testing.assert_allclose(bank[..., 1], bank[..., 2], atol=TOL, rtol=0)
        copy = probabilities["pre_kick_copy"]
        np.testing.assert_allclose(copy, np.broadcast_to(copy[1], copy.shape), atol=TOL, rtol=0)
        for bank in probabilities.values():
            pooled = bank.sum(axis=2)
            np.testing.assert_allclose(pooled, np.broadcast_to(pooled[1], pooled.shape),
                                       atol=TOL, rtol=0)
        stations = [{"clock": calibration[2], "receiver_reference": reference(readers, rng),
                     "counts": {label: counted(rng, p, admission)
                                for label, p in probabilities.items()}}
                    for rng, calibration in zip(rngs, calibrations, strict=True)]
        measurements.append({"path": path, "drive_cases": cases, "stations": stations})
    coordinates = len(measurements)*len(SEEDS)*len(recoil.KICKS)*3*2*sum(
        2**stop + 1 for _, _, stop, _ in SETTINGS)
    assert coordinates < FAMILY
    return {"source": source, "excluded_singletons": dict(skipped), "seeds": SEEDS,
            "opposite_phase_settings": recoil.KICKS.tolist(), "shots_per_setting": SHOTS,
            "family": FAMILY, "phase_references": phase_references,
            "outcomes_after_preparation": OUTCOMES, "settings": SETTINGS,
            "count_axes": ("kick", "heralded_line", "refusal then sign/outcome pairs"),
            "summary": contrast_summary(measurements), "measurements": measurements}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("records", type=Path)
    cli.add_argument("topology", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = run(args.records, args.topology)
    payload = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    receipt = Path(__file__).with_name("impulse.json.gz")
    if args.write:
        receipt.write_bytes(gzip.compress(payload, mtime=0))
    elif gzip.decompress(receipt.read_bytes()) != payload:
        raise SystemExit("Changed two-port arrival phase records")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
