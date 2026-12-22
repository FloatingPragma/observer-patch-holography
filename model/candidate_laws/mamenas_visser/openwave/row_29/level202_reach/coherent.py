"""Read all three polarization axes after a retained level-202 comparison."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from model.experiments.mamenas_visser_formation.reference import operators

HERE = Path(__file__).resolve().parent
SHOTS = 2**20
SEEDS = (2026125791, 2026125803)
E = np.eye(6, dtype=complex)
HOST, A, B = E[:3]
PAIRS = {
    "Z": (A, B),
    "X": ((A + B) / np.sqrt(2), (A - B) / np.sqrt(2)),
    "Y": ((A + 1j * B) / np.sqrt(2), (A - 1j * B) / np.sqrt(2)),
}
ARMS = ("retained", "copied_launch_axis", "ordinary_delivery")


def probabilities(p, q, launch, detector, arm):
    target = np.stack([np.outer(HOST, v) for v in detector])
    if arm == "copied_launch_axis":
        inputs = [launch[j] * E[j] for j in (1, 2)]
    else:
        inputs = [launch]
    result = np.zeros((2, 3))
    for bit in range(2):
        u = sum(operators(p, q, bit))
        np.testing.assert_allclose(u, np.eye(6), atol=2e-14, rtol=0)
        for ray in inputs:
            wave = np.outer(ray, HOST)
            branch = (wave + (1 - 2 * bit) * wave.T) / 2
            branch_weight = float(np.vdot(branch, branch).real)
            if arm == "ordinary_delivery":
                result[bit, 2] += branch_weight
            else:
                output = u @ branch @ u.T
                measured = abs(np.einsum("sij,ij->s", target.conj(), output)) ** 2
                result[bit, :2] += measured
                result[bit, 2] += branch_weight - measured.sum()
    np.testing.assert_allclose(result.sum(), 1, atol=2e-14, rtol=0)
    return result


def run():
    data = (HERE / "records.json.gz").read_bytes()
    reach = json.loads(gzip.decompress(data))
    a, b = reach["probe"]["receipts"]["native_inert"]["path"][-2:]
    p, q = a[1], b[1]
    assert all(
        np.array_equal(frame[p], -frame[q]) for frame in candidate.port_vectors()
    )
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    readouts = []
    for arm in ARMS:
        for label, launches in PAIRS.items():
            for sign, launch in enumerate(launches):
                for axis, detector in PAIRS.items():
                    exact = probabilities(p, q, launch, detector, arm)
                    if arm == "ordinary_delivery":
                        expected = np.array([0, 0, 0.5])
                    elif arm == "copied_launch_axis":
                        overlap = np.array(
                            [
                                [abs(np.vdot(v, ray)) ** 2 for ray in (A, B)]
                                for v in detector
                            ]
                        )
                        dephased = overlap @ (abs(launch[1:3]) ** 2)
                        expected = np.r_[dephased / 4, 0.25]
                    else:
                        expected = np.r_[
                            [abs(np.vdot(v, launch)) ** 2 / 4 for v in detector], 0.25
                        ]
                    np.testing.assert_allclose(
                        exact, np.repeat(expected[None], 2, axis=0), atol=2e-14, rtol=0
                    )
                    probabilities0 = np.maximum(exact.ravel(), 0)
                    counts = [
                        lab.multinomial(
                            SHOTS, probabilities0 / probabilities0.sum()
                        ).reshape(2, 3)
                        for lab in labs
                    ]
                    readouts.append(
                        {
                            "arm": arm,
                            "launch_axis": label,
                            "launch_sign": sign,
                            "read_axis": axis,
                            "complete_law": exact.tolist(),
                            "stations": [n.tolist() for n in counts],
                        }
                    )
    matches = [
        r
        for r in readouts
        if r["arm"] == "retained" and r["launch_axis"] == r["read_axis"]
    ]
    errors = sum(
        sum(bank[r["launch_sign"] ^ 1] for bank in station)
        for r in matches
        for station in r["stations"]
    )
    admitted = sum(
        sum(sum(bank[:2]) for bank in station)
        for r in matches
        for station in r["stations"]
    )
    assert admitted > 6 * SHOTS - 10000 and errors == 0
    return {
        "geometry_receipt_sha256": sha256(data).hexdigest(),
        "source": a,
        "receiver": b,
        "seeds": SEEDS,
        "starts_per_station_and_bank": SHOTS,
        "readouts": readouts,
        "matching_axis_retained_admissions": admitted,
        "matching_axis_wrong_signs": errors,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    receipt = HERE / "coherent_records.json.gz"
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        with receipt.open("xb") as handle:
            handle.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(receipt.read_bytes()) != data:
        raise ValueError("Retained phase records differ")
    print(
        result["matching_axis_retained_admissions"], result["matching_axis_wrong_signs"]
    )


if __name__ == "__main__":
    main()
