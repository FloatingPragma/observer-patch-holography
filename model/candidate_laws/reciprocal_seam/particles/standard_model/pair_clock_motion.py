"""Test the phase difference of two charged weak-pair branches at equal momentum."""

import argparse
import json
from math import cos, log, pi, sqrt
from pathlib import Path

import numpy as np

from .composite_inertia import GUIDES, SHOTS, TIMES, guide_operator, lowest, ramsey

OUT = Path(__file__).with_name("pair-clock-motion.json")
ERROR = float(np.arcsin(sqrt(2) * sqrt(2 * log(2 * 2000 / 0.01) / SHOTS)) / TIMES[-1])


def exact_line(k, odd):
    # Independent bound-coordinate solution. In the two occupied relative
    # bases the inverse decay parameter is 17 (symmetric) or 16 (singlet).
    return 17 + odd - cos(k / 2) ** 2 / (17 - odd)


def examine(length, source, rng):
    builders = [guide_operator(length, 2, odd) for odd in (False, True)]
    points = []
    for j in (-3, -2, -1, 0, 1, 2, 3):
        k = 2 * pi * j / length
        lines = [lowest(*operator, length, j)[0] for operator in builders]
        analytic = [exact_line(k, odd) for odd in (False, True)]
        assert max(abs(a - b) for a, b in zip(lines, analytic, strict=True)) < 2e-9
        difference = lines[1] - lines[0]
        phase, counts = ramsey(difference, rng)
        assert abs(difference - phase) < ERROR
        points.append(
            {
                "momentum_index": j,
                "guide_translation_phase": k,
                "symmetric_and_singlet_frequency": lines,
                "signed_phase_gap_from_detector": phase,
                "signed_phase_gap_interval": [phase - ERROR, phase + ERROR],
                "xy_brights": counts,
            }
        )
    base = next(o for o in points if o["momentum_index"] == 0)
    for item in points:
        if item is not base:
            assert (
                item["signed_phase_gap_interval"][0]
                > base["signed_phase_gap_interval"][1]
            )
    # A common vacuum shift or any chemical-potential term acts equally at
    # both fixed-stock preparations and cancels from their beat frequency.
    return {
        "source": source,
        "ports": length,
        "momentum_comparisons": points,
        "resolved_positive_changes_at_nonzero_momentum": len(points) - 1,
    }


def measure():
    rng = np.random.default_rng(202612031046)
    routes = json.loads(GUIDES.read_bytes())["two_booked_guides"]
    return {
        "scope": "Independent Ramsey phase acquisition for two same-charge, same-stock-count weak-pair modes on the same prepared guides. The spectrum is sampled at equal cyclic translation phase. This does not posit an observer's proper clock or calibrated mechanical momentum.",
        "shot_count_per_quadrature": SHOTS,
        "exposure_schedule": TIMES,
        "joint_99_phase_gap_radius": ERROR,
        "panels": [
            examine(len(r["guide_coordinates"]), r["birth"], rng) for r in routes
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    new = json.loads(json.dumps(measure(), allow_nan=False))
    if args.verify:
        assert new == json.loads(OUT.read_bytes())
        print(
            "Verified two charged-pair rest comparisons, twelve changed phase gaps, and exact pair bands."
        )
    else:
        print(json.dumps(new, indent=2))
