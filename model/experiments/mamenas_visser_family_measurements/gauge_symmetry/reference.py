"""Measure the central response using a coherent bypass with a shared sector flag."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import cell
from .__main__ import current

HERE = Path(__file__).resolve().parent
N = 2**32


def run():
    weak = json.loads((HERE / "tangent.json").read_bytes())["booked_service_contrast"]
    # Eight independent average means, each over 30 equal seam banks. Both
    # paths use the same outcome flag k. The first-triplet sample is uniform.
    rng = np.random.default_rng(459517)
    output = []
    for model in ("paper", "traceless"):
        ds = current(model)
        for sector in (0, 1):
            block = slice(3 * sector, 3 * sector + 3)
            for lab in range(2):
                rows, bias = [], []
                for a, b in cell().seams:
                    gamma, delta = mv.seam_terms(ds[a], ds[b])
                    arm = mv.kraus(mv.seam_unitary((gamma, delta), weak))[sector][
                        block, block
                    ]
                    overlap = np.trace(arm) / 3
                    up = int(rng.binomial(N, (1 + overlap.imag) / 2))
                    rows.append(up)
                    linear_norm = mv.THETA * np.linalg.norm(gamma[block, block], ord=2)
                    quadratic_norm = mv.THETA * np.linalg.norm(
                        delta[block, block], ord=2
                    )
                    # Imaginary trace receives no second order contribution from
                    # the square of a skew-Hermitian matrix (its trace is real).
                    # The commutator term also has zero trace within each block.
                    bias.append(
                        weak**2 * (linear_norm + weak * quadratic_norm) ** 3 / 6
                    )
                derivative = (2 * sum(rows) / (30 * N) - 1) / weak
                radius = np.sqrt(2 * np.log(2 * 8 / 0.01) / (30 * N)) / weak + np.mean(
                    bias
                )
                output.append(
                    {
                        "model": model,
                        "sector": sector,
                        "reader": lab + 1,
                        "positive_path_quadrature_counts": rows,
                        "measured_average_slope": round(derivative, 9),
                        "joint_interval": np.round(
                            [derivative - radius, derivative + radius], 9
                        ).tolist(),
                    }
                )
    return {
        "schema": "oph.mv.gauge.reference.v1",
        "s": weak,
        "per_seam_trials": N,
        "joint_confidence": 0.99,
        "dilation": "coherent control of P_k bypass versus W P_k, same register and sector flag in both arms",
        "expected_first_sector_paper_slope": -mv.THETA / 12,
        "panels": output,
    }


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--check", action="store_true")
    args = arg.parse_args()
    report = json.dumps(run(), indent=2) + "\n"
    target = HERE / "reference.json"
    if args.check:
        if target.read_text() != report:
            raise SystemExit("Coherent path receipt differs")
        print("Reproduced all eight coherent path panels.")
    else:
        target.write_text(report)
