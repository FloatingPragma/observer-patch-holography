"""Reconstruct time and fringe readings and diagonalize the physical open ends."""

import argparse
import json
from math import acos, cos, floor, pi, sin, tan
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh_tridiagonal


HERE = Path(__file__).resolve().parent


def contrast(counts):
    if counts.shape[-1] != 4 or np.any(counts < 0):
        raise ValueError("Invalid signed record")
    total = counts.sum(axis=-1)
    if not np.all(total == 2**56):
        raise ValueError("Incomplete held sign bank")
    return (
        (counts[..., 0] - counts[..., 1]) + (counts[..., 3] - counts[..., 2])
    ) / total


def wave_number(counts, stride):
    bank = contrast(counts)
    center = bank[:, 0]
    power = np.vdot(center, center).real
    if power <= 0:
        raise ValueError("Missing fringe at the center")
    # The two wide neighbors and center are on the same parity of dimer.
    cosine = np.vdot(center, (bank[:, 3] + bank[:, 4]) / 2).real / power
    nearest = -np.vdot(center, (bank[:, 1] + bank[:, 2]) / 2).real / power
    if not (cos(pi / stride) < nearest <= 1 and -1 <= cosine <= 1):
        raise ValueError("Spatial stencil is aliased or outside the cosine range")
    return acos(cosine) / stride


def physical_spectrum(name, scale, n):
    a = 1 / 8
    scaled_gap = (1 + 1 / (4 * (scale + 1))) / 16
    if name.startswith("oscillating"):
        scaled_gap = 1 / 20 if scale % 2 else 3 / 40
    b = a - scaled_gap / scale
    if name.startswith("reduced_unlike"):
        b *= 3 / 4
    diagonal = np.zeros(n)
    diagonal[0] = tan(b / 2) / tan(a / 2)
    diagonal[-1] = -tan(a / 2) * tan(b / 2)
    # R+Rᵀ reduces to two reversed real tridiagonal blocks with this spectrum.
    values = eigvalsh_tridiagonal(diagonal, np.ones(n - 1), check_finite=True)
    phases = np.arccos(values[::-1] / 2)
    frequencies = 2 * np.arcsin(
        np.sqrt(sin((a - b) / 2) ** 2 + sin(a) * sin(b) * np.sin(phases / 2) ** 2)
    )
    return phases, frequencies


def inside(value, interval):
    return interval[0] <= value <= interval[1]


def check(directory):
    record = json.loads((directory / "records.json").read_bytes())
    output = {}
    with np.load(directory / "counts.npz", allow_pickle=False) as tape:
        for name, arm in record["complete_panels"].items():
            scale, n = arm["scale"], arm["dimers"]
            q_theory, theta_theory = physical_spectrum(name, scale, n)
            verified, swaps = 0, 0
            lines = arm["complete_held_lines"]
            for i, line in enumerate(lines):
                rank = line["rank_in_full_temporal_scout"]
                key = f"{name}|{rank}_"
                lag = floor(pi / (2 * arm["complete_scout_peak_tags"][rank - 1]))
                zero, later = contrast(tape[key + "time"])
                theta = acos(later / zero) / lag
                raw_q = [
                    wave_number(tape[key + parity], max(4, 2 * scale))
                    for parity in ("even", "odd")
                ]
                if not inside(theta, line["physical_phase"]) or not all(
                    inside(q, ci)
                    for q, ci in zip(raw_q, line["two_separate_spatial_q"], strict=True)
                ):
                    raise ValueError(
                        "Independent time or spatial count reduction disagrees"
                    )
                q_matches = [
                    j
                    for j, q in enumerate(q_theory)
                    if inside(q, line["raw_ordinary_q"])
                ]
                if len(q_matches) != 1:
                    raise ValueError(
                        "The ordinary spatial record fails to identify one open-end mode"
                    )
                j = q_matches[0]
                if j + 1 != line["boundary"]["boundary_rank"] or not inside(
                    theta_theory[j], line["physical_phase"]
                ):
                    raise ValueError(
                        "Time and space fail to identify the same open-end mode"
                    )
                matched = lines[(i + 1) % len(lines)]["physical_phase"]
                swaps += int(not inside(theta_theory[j], matched))
                verified += 1
            if swaps != len(lines):
                raise ValueError("A mispaired clock provides a spurious wave")
            output[name] = {
                "independent_time_and_space_matches": verified,
                "mispaired_clocks_rejected": swaps,
            }
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--directory", type=Path, default=HERE)
    limits = check(cli.parse_args().directory.resolve())
    print(json.dumps(limits, indent=2))
