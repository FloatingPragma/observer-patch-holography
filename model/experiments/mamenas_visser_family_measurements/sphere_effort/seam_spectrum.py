"""Predict the angular gap of both sector hands from an independently booked SWAP contrast."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import overlap_records, rank_one

HERE = Path(__file__).resolve().parent
RESULT = HERE / "seam_spectrum.json"
EDGE = (0, 1)
STOCKS = (0.0, 0.16, 0.64, 1.44, 1.9)
SHOTS = 1 << 20
SEED = 281941
ALPHA = 0.01 / (len(STOCKS) * (1 + 2 * 2 * 2 * 3))


def coeffs(sector):
    a, b = law.port_vectors()[sector][list(EDGE)]
    return (
        float((a + b) @ (a + b)) / 16,
        float(np.linalg.norm(np.cross(a, b)) ** 2) / 64,
    )


def expected_angle(phi, coefficients, commutator):
    linear, quadratic = coefficients
    return float(law.THETA * np.sqrt(linear * phi + commutator * quadratic * phi**2))


def gap_from_counts(rows):
    # All diagonal entries are positive in the registered range on this seam.
    def invert(probabilities):
        cosine = (sum(np.sqrt(probabilities)) - 1) / 2
        return float(np.arccos(np.clip(cosine, -1, 1)))

    p = np.array(rows) / SHOTS
    intervals = [
        binomtest(h, SHOTS).proportion_ci(confidence_level=1 - ALPHA) for h in rows
    ]
    lower, upper = zip(*intervals, strict=True)
    return {
        "axis_returns": rows,
        "radians_per_service": invert(p),
        "joint_99pct": [invert(upper), invert(lower)],
    }


def record():
    rng = np.random.default_rng(SEED)
    x, y, _ = np.eye(3)
    results = []
    for nominal in STOCKS:
        reference = np.sqrt(1 - nominal / 2) * x + np.sqrt(nominal / 2) * y
        stock = overlap_records(
            rank_one(x), rank_one(reference), rng, SHOTS, alpha=ALPHA
        )
        phi = stock["phi_estimate"]
        panels = []
        for sector in range(2):
            constants = coeffs(sector)
            for changed in (False, True):
                uses_commutator = not changed
                upper_bound = expected_angle(2.0, constants, uses_commutator)
                if upper_bound >= np.pi / 2:
                    raise ValueError(
                        "The positive-diagonal decoder does not cover this setting"
                    )
                operators = law.seam_kraus(
                    EDGE, np.sqrt(phi), commutator=uses_commutator
                )
                probabilities = []
                for axis in np.eye(3):
                    launch = rank_one(axis, sector)
                    probabilities.append(
                        np.clip(
                            law.probability(law.channel(operators, launch), launch),
                            0,
                            1,
                        )
                    )
                readers = [
                    gap_from_counts(
                        [int(rng.binomial(SHOTS, p)) for p in probabilities]
                    )
                    for _ in range(2)
                ]
                panels.append(
                    {
                        "sector": sector,
                        "commutator": uses_commutator,
                        "coefficients_A_B": constants,
                        "forecast": expected_angle(phi, constants, uses_commutator),
                        "forecast_from_stock_interval": [
                            expected_angle(v, constants, uses_commutator)
                            for v in stock["phi_interval"]
                        ],
                        "readers": readers,
                    }
                )
        results.append(
            {
                "source_squared_mismatch": nominal,
                "stock_booking": stock,
                "panels": panels,
            }
        )
    return {
        "schema": "oph.mv.maintenance.seam_spectrum.v1",
        "seed": SEED,
        "edge": EDGE,
        "shots_per_bank": SHOTS,
        "controlled_axes": ["x", "y", "z"],
        "joint_confidence_at_least": 0.99,
        "results": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(record(), indent=2, allow_nan=False) + "\n"
    if args.check:
        if RESULT.read_text() != text:
            raise SystemExit("Angular readout differs")
        print("Matched all seam-spectrum banks.")
    else:
        RESULT.write_text(text)
