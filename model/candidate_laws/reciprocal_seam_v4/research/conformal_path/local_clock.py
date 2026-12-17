"""Identify the visible normal-mode rotations from pair readings alone."""

import json
from pathlib import Path

import numpy as np

from .history import ordered

HERE = Path(__file__).resolve().parent


def identify(correlation, threshold=1e-8):
    """Shift the row space by one tick. No stiffness matrix enters."""
    # A three-tick column stride keeps all frequencies within one period.
    panel = np.arange(512)[:, None] + np.arange(0, 512, 3)
    if len(correlation) < 1024:
        raise ValueError("Need the 1024-lag experiment")
    u, s, _ = np.linalg.svd(correlation[panel], full_matrices=False)
    rank = int(sum(s > threshold))
    if rank == 0 or rank == len(s):
        raise ValueError("No resolved finite spectral support")
    shift = np.linalg.lstsq(u[:-1, :rank], u[1:, :rank], rcond=None)[0]
    angles = np.sort(-np.angle(np.linalg.eigvals(shift)))
    design = np.exp(-1j * np.outer(np.arange(len(correlation)), angles))
    weights = np.linalg.lstsq(design, correlation, rcond=None)[0]
    if np.min(weights.real) <= 0:
        raise ValueError("Spectral reconstruction lost positivity")
    return (
        angles,
        weights.real,
        {
            "rank": rank,
            "threshold": threshold,
            "least_kept": float(s[rank - 1]),
            "largest_rejected": float(s[rank]),
            "max_residual": float(max(abs(design @ weights.real - correlation))),
        },
    )


def clocks(data):
    result = {}
    for source, signals in data["vacuum"].items():
        if len(signals) < 1025:
            continue
        signal, _, qs = identify(ordered(signals))
        two, w, qr = identify(ordered(data["calibration"][source]))
        plus = two > 0
        if (
            not np.all(signal > 0)
            or np.count_nonzero(plus) != len(signal)
            or len(two) != 2 * len(signal)
        ):
            raise ValueError("Unmatched lines on the reference and signal runs")
        gaps = np.log(w[plus] / w[~plus][::-1])
        result[source] = {
            "signal": qs,
            "calibration": qr,
            "signal_angles": signal.tolist(),
            "reference_modular_gaps": gaps.tolist(),
            "max_pair_error": float(max(abs(two[plus] + two[~plus][::-1]))),
            "max_gap_error": float(max(abs(gaps - signal))),
            "double_clock_error": float(max(abs(2 * gaps - signal))),
        }
    return result


if __name__ == "__main__":
    print(
        json.dumps(
            clocks(json.loads((HERE / "probabilities.json").read_bytes())), indent=2
        )
    )
