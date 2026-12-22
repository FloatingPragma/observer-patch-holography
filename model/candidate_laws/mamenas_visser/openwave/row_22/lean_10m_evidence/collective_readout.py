"""Read a local polarization tensor and a three-port cycle on archived formations."""

import argparse
import gzip
from itertools import combinations
import json
from math import log, sqrt

import numpy as np

from ..archive_colour_families import measure as archive


SHOTS = 2**20
SEEDS = (409211, 409219)
EDGES = tuple(combinations(range(3), 2))


def recorded_owners():
    data = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    run = json.loads(archive.RUN.read_bytes())
    archive.verify_excerpt(data["excerpts"], run["archive"], data["source"])
    return data["excerpts"]


def sources():
    for owner in recorded_owners():
        sectors = [(owner["sector_word"] >> port) & 1 for port in range(12)]
        for sweep, (frames, _) in archive.replay_owner(owner).items():
            # The source was initialized on the first axis of its recorded sector.
            yield owner["reported_row"], sweep, sectors, frames[:, :, 0]


def original_intensity_changes():
    """Two original readers compare the same port at pairs of nonoverlapping dates."""
    groups = {0: [], 1: []}
    for owner in recorded_owners():
        words = np.frombuffer(bytes.fromhex(owner["clicks_hex"]), dtype="<u2").reshape(1000, 2)
        reads = ((words[:, :, None] >> np.arange(12)) & 1).astype(int)
        differences = reads[500:] - reads[:500]
        paired = differences[:, 0] * differences[:, 1]
        for port in range(12):
            groups[(owner["sector_word"] >> port) & 1].append(paired[:, port])
    result = {}
    for sector, panels in groups.items():
        pairs = np.concatenate(panels)
        half_width = sqrt(2 * log(2 * len(groups) / .01) / pairs.size)
        result[sector] = {"nonoverlapping_date_pairs": pairs.size,
                          "mean_signed_product": float(pairs.mean()),
                          "simultaneous_99_half_width": half_width}
    return result


def polarization_components(rates):
    return np.r_[rates[0] - rates[1], (rates[0] + rates[1] - 2*rates[2])/sqrt(3),
                 rates[3:6] - rates[6:9], rates[9:12] - rates[12:15]]


def polarization():
    readers = [np.random.default_rng(seed) for seed in SEEDS]
    readings = [[], []]
    actual = []
    for _, _, _, axes in sources():
        for axis in axes:
            axial = axis**2
            pairs = [(axis[i], axis[j]) for i, j in EDGES]
            diagonal = [(x+y)**2/2 for x, y in pairs] + [(x-y)**2/2 for x, y in pairs]
            circular = [(x*x+y*y)/2 for x, y in pairs] * 2
            probabilities = np.clip(np.r_[axial, diagonal, circular], 0, 1)

            actual.append(polarization_components(probabilities))
            for history, rng in zip(readings, readers, strict=True):
                history.append(polarization_components(rng.binomial(SHOTS, probabilities)/SHOTS))
    actual = np.array(actual)
    assert np.max(np.abs(actual[:, 5:])) == 0
    np.testing.assert_allclose((actual**2).sum(axis=1), 4/3, rtol=0, atol=2e-12)
    n = len(actual)
    # Simultaneous individual yes/no bounds over stations, ports, dates and settings.
    probability_error = sqrt(log(2 * 2 * n * 15 / .01)/(2*SHOTS))
    real_error = np.array([2, 4/sqrt(3), 2, 2, 2]) * probability_error
    matrix_error = sqrt(n) * np.linalg.norm(real_error)
    singular = [np.linalg.svd(np.array(station)[:, :5], compute_uv=False)[-1]
                for station in readings]
    circular_max = max(np.max(np.abs(np.array(station)[:, 5:])) for station in readings)
    assert min(singular) > matrix_error and circular_max < 2 * probability_error
    return {"port_epochs": n, "detector_settings_per_port_epoch": 15,
            "original_intensity_change_by_sector": original_intensity_changes(),
            "smallest_real_singular_values": singular,
            "simultaneous_99_singular_value_error_upper": matrix_error,
            "max_measured_circular_difference": circular_max,
            "simultaneous_99_circular_difference_error": 2*probability_error}


def sign_law(x, y, z):
    """Two SWAP signs on AB then BC, with no frame turn between the two assays."""
    xy, yz, xz = x @ y, y @ z, x @ z
    cycle = xy * yz * xz
    signs = np.array([1, -1])
    joint = (1 + signs[:, None]*xy**2 + signs[None, :]*(yz**2 + xz**2)/2
             + signs[:, None]*signs[None, :]*cycle)/4
    assert joint.min() > -1e-12
    return np.clip(joint, 0, 1).ravel(), cycle


def triangles():
    readers = [np.random.default_rng(seed) for seed in SEEDS]
    observations = []
    for row, sweep, sectors, axes in sources():
        embedded = np.zeros((12, 6))
        for port, tag in enumerate(sectors):
            embedded[port, 3*tag:3*tag+3] = axes[port]
        for face in archive.FACES:
            ends = embedded[list(face)]
            probs, cycle = sign_law(*ends)
            independent = ((ends[0] @ ends[1]) * (ends[1] @ ends[2]))**2
            estimates = []
            for rng in readers:
                counts = rng.multinomial(SHOTS, probs/probs.sum())
                estimates.append(float(counts @ [1, -1, -1, 1])/SHOTS)
            marks = sum(sectors[p] for p in face)
            observations.append((row, sweep, face, marks, cycle, independent, estimates))
    # The recorded observable is ±1 and has range width two.
    error = sqrt(2 * log(2 * len(observations) * len(readers) / .01) / SHOTS)
    groups = {}
    for marks in range(4):
        records = [r for r in observations if r[3] == marks]
        groups[marks] = {
            "face_epochs": len(records),
            "both_labs_positive": sum(min(r[6]) > error for r in records),
            "both_labs_negative": sum(max(r[6]) < -error for r in records),
            "exact_cycle_min_max": [min(r[4] for r in records), max(r[4] for r in records)],
        }
    lowest = min(observations, key=lambda r: r[4])
    # Two three-stock controls have equal pair overlap squares but opposite cycle sign.
    for sign in (-1, 1):
        gram = np.array([[1, .4, sign*.4], [.4, 1, .4], [sign*.4, .4, 1]])
        vectors = np.linalg.cholesky(gram)
        probs, cycle = sign_law(*vectors)
        np.testing.assert_allclose(cycle, sign*.064, atol=1e-14)
        np.testing.assert_allclose(probs @ [1, -1, -1, 1], cycle, atol=1e-14)
        source = np.einsum("i,j,k->ijk", *vectors)
        direct = []
        for first in (1, -1):
            selected = (source + first * source.swapaxes(0, 1)) / 2
            for second in (1, -1):
                returned = (selected + second * selected.swapaxes(1, 2)) / 2
                direct.append(np.vdot(returned, returned).real)
        np.testing.assert_allclose(probs, direct, rtol=0, atol=1e-14)
    return {"face_epochs_by_marks": groups, "joint_sign_error_99": error,
            "lowest_cycle": {"row": lowest[0], "sweep": lowest[1], "face": lowest[2],
                "same_three_stock_sign_product": lowest[4],
                "separate_fresh_pairs_sign_product": lowest[5], "station_means": lowest[6]}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("read", choices=("polarization", "triangles"))
    choice = parser.parse_args().read
    result = polarization() if choice == "polarization" else triangles()
    print(json.dumps({"archive_receipt_sha256": archive.digest(archive.RECEIPT),
                      "shots_per_setting": SHOTS, "station_seeds": SEEDS, **result},
                     indent=2, allow_nan=False))
