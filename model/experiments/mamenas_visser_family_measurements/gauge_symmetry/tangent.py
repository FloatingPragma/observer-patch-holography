"""Certify the number of locally readable infinitesimal seam directions from counts."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import cell
from .__main__ import current

HERE = Path(__file__).resolve().parent
N = 2**39
STOCK_TRIALS = 2**35
PAIRS = ((0, 1), (1, 2), (2, 0))


def receivers():
    axes = np.eye(3)
    rows = []
    for sector in range(2):
        for a, b in PAIRS:
            rows.append((sector, axes[a], (axes[a] + axes[b]) / np.sqrt(2)))
    # Two diagonal differences and three off-diagonal symmetric directions.
    for a, b in PAIRS:
        rows.append((0, axes[a], (axes[a] + 1j * axes[b]) / np.sqrt(2)))
    for a, b in PAIRS[:2]:
        rows.append(
            (0, (axes[a] + axes[b]) / np.sqrt(2), (axes[a] + 1j * axes[b]) / np.sqrt(2))
        )
    return rows


def run():
    rng = np.random.default_rng(93853)
    # For these pure stocks p(SWAP minus on ab) = Phi/4, aa and bb always return plus.
    designed_s = 0.002
    mis = int(rng.binomial(STOCK_TRIALS, designed_s**2 / 4))
    s = np.sqrt(4 * mis / STOCK_TRIALS)
    menu = receivers()
    count = 2 * 2 * len(cell().seams) * len(menu) * 2
    radius = np.sqrt(np.log(2 * count / 0.01) / (2 * N))
    panels = []
    for setting in ("registered", "paper"):
        ds = current(setting)
        for reader in range(2):
            rows, entry_errors, ratios = [], [], []
            for a, b in cell().seams:
                gamma, delta = mv.seam_terms(ds[a], ds[b])
                ks = mv.kraus(mv.seam_unitary((gamma, delta), s))
                banks, errors, row = [], [], []
                for sector, src, det in menu:
                    span = slice(3 * sector, 3 * sector + 3)
                    p0 = abs(np.vdot(det, src)) ** 2
                    p1 = abs(np.vdot(det, ks[sector][span, span] @ src)) ** 2
                    n0, n1 = (int(rng.binomial(N, np.clip(p, 0, 1))) for p in (p0, p1))
                    banks.append([n0, n1])
                    row.append((n1 - n0) / (N * s))
                    # Conjugation on the HS space has skew-adjoint generator.
                    # Its norm is at most twice the matrix spectral norm.
                    linear_norm = (
                        2 * mv.THETA * np.linalg.norm(gamma[span, span], ord=2)
                    )
                    quadratic_norm = (
                        2 * mv.THETA * np.linalg.norm(delta[span, span], ord=2)
                    )
                    error = s * (
                        quadratic_norm + (linear_norm + s * quadratic_norm) ** 2 / 2
                    )
                    errors.append(2 * radius / s + error)
                rows.append(banks)
                entry_errors.append(errors)
                ratios.append(row)
            spectral_error = np.linalg.norm(entry_errors)
            singular = np.linalg.svd(ratios, compute_uv=False)
            panels.append(
                {
                    "current": setting,
                    "reader": reader + 1,
                    "before_after_clicks": rows,
                    "singular_values_of_difference_quotient": singular.tolist(),
                    "upper_bound_operator_norm_error": round(float(spectral_error), 10),
                    "certified_minimum_tangent_rank": int(
                        np.count_nonzero(singular > spectral_error)
                    ),
                }
            )
    return {
        "schema": "oph.mv.gauge.observed_rank.v1",
        "booked_service_contrast": s,
        "stock_trials_per_pair": STOCK_TRIALS,
        "aa_bb_ab_minus": [0, 0, mis],
        "enrolled_per_spin_probability": N,
        "joint_confidence_at_least": 0.99,
        "number_of_probability_intervals": count,
        "seams": list(cell().seams),
        "analyzers": "six real coordinate-pair superpositions in sectors 0 and 1, then five circular readouts of sector 0",
        "panels": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    report = run()
    for row in report["panels"]:
        row["singular_values_of_difference_quotient"] = np.round(
            row["singular_values_of_difference_quotient"], 10
        ).tolist()
    text = json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n"
    path = HERE / "tangent.json"
    if args.check:
        if path.read_text() != text:
            raise SystemExit("Counted current ranks differ")
        print("Reproduced both weak-response rank measurements.")
    else:
        path.write_text(text)
