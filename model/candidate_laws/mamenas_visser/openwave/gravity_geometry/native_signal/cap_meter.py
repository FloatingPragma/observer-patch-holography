"""Calibrate the actual signed source lines and the one-mark modular remainder on seam (0,5)."""

import argparse
import json
import math
import sys
import numpy as np

from apparatus import HERE, energy_lines
from formation import reference

sys.path.insert(0, str(HERE.parent / "row19_overlap"))
from work import signed_axis, dot_negative  # noqa: E402

N = 2**26
ALLOWANCE = math.sqrt(math.log(2 * 50 / 0.01) / (2 * N))
PAIRS = ((0, 1), (0, 2), (1, 1), (1, 2))
BASE = np.array([4, 2, 2, 1]) / 9
TRANSFER = np.array([1, -1, -1, 1]) / 24


def interval(center, allowance):
    return [center - allowance, center + allowance]


def measure():
    seam = (0, 5)
    gap, lines = energy_lines(seam)
    enrolled_gap, _, _, enrolled_modes = signed_axis(seam)
    np.testing.assert_allclose(gap, enrolled_gap, atol=1e-13)
    np.testing.assert_allclose(
        abs(lines.conj() @ enrolled_modes) ** 2, np.eye(3), atol=1e-13
    )
    sources = [np.r_[line, np.zeros(3)] for line in lines]
    branch = reference.operators(*seam, 1, 1)
    for energy, source in zip((-1, 0, 1), sources, strict=True):
        np.testing.assert_allclose(
            branch[0] @ source, np.exp(-1j * energy * gap) * source, atol=1e-13
        )
        np.testing.assert_allclose(branch[1] @ source, 0, atol=1e-13)
    rng = np.random.default_rng(1912052026)
    calibrations = []
    for low in (0, 1):
        # Ordinary service at a registered nonzero comparison, with two phase-sensitive analyzers.
        lower, upper = sources[low : low + 2]
        plus = (lower + upper) / math.sqrt(2)
        sine = (lower - 1j * upper) / math.sqrt(2)
        final = branch[0] @ plus
        quadrature = np.array([abs(np.vdot(v, final)) ** 2 for v in (plus, sine)])
        clicks = rng.binomial(N, quadrature)
        angle = math.atan2(*(2 * clicks / N - 1)[::-1])
        angular_error = math.asin(2 * math.sqrt(2) * ALLOWANCE)
        attempts = rng.multinomial(N, [0.5, 0.5])
        minus = [
            int(rng.binomial(n, dot_negative(v, lower)))
            for n, v in zip(attempts, (lower, upper), strict=True)
        ]
        accepted = attempts - minus
        weights = accepted / N
        log_odds = math.log(weights[0] / weights[1])
        odds_range = [
            math.log((weights[0] - ALLOWANCE) / (weights[1] + ALLOWANCE)),
            math.log((weights[0] + ALLOWANCE) / (weights[1] - ALLOWANCE)),
        ]
        assert (
            odds_range[0] < math.log(2) < odds_range[1]
            and abs(angle - gap) < angular_error
        )
        calibrations.append(
            dict(
                phase_counts=clicks.tolist(),
                gap=angle,
                gap_interval=interval(angle, angular_error),
                uniform_attempts=attempts.tolist(),
                rejected_minus=minus,
                log_odds=log_odds,
                log_odds_interval=odds_range,
            )
        )
    negative = [dot_negative(sources[a], sources[b]) for a, b in PAIRS]
    panels = []
    for law in (BASE, BASE - TRANSFER, BASE + TRANSFER):
        occupied = rng.multinomial(N, law)
        minus = rng.binomial(occupied, negative)
        panels.append(np.column_stack((occupied - minus, minus)))
    ref = panels[0][:, 0] / N
    # The reference bulk word and common middle word both have zero signed energy.
    remainder = math.log(ref[1] / ref[2])
    remainder_bounds = [
        math.log((ref[1] - ALLOWANCE) / (ref[2] + ALLOWANCE)),
        math.log((ref[1] + ALLOWANCE) / (ref[2] - ALLOWANCE)),
    ]
    occupancy_change = (panels[2][2].sum() - panels[1][2].sum()) / N
    charge = remainder * occupancy_change
    charge_limits = [
        x * y
        for x in remainder_bounds
        for y in interval(occupancy_change, 2 * ALLOWANCE)
    ]
    lo, hi = min(charge_limits), max(charge_limits)
    assert (
        remainder_bounds[0] < -math.log(2) < remainder_bounds[1]
        and lo < math.log(2) / 12 < hi
    )
    return dict(
        seam=list(seam),
        seeds=1912052026,
        trials_per_bank=N,
        local_clocks=calibrations,
        reference_and_held_joint_counts=[p.tolist() for p in panels],
        zero_energy_bulk_to_middle_log_ratio=remainder,
        residual_interval=remainder_bounds,
        mean_collar_contrast=charge,
        simultaneous_99_interval=[lo, hi],
        predicted_contrast=math.log(2) / 12,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    options = cli.parse_args()
    value = json.loads(
        json.dumps(measure()), parse_float=lambda x: float(f"{float(x):.10g}")
    )
    path = HERE / "cap-meter.json"
    if options.write:
        path.write_text(json.dumps(value, indent=2) + "\n")
    else:
        assert json.loads(path.read_text()) == value
    print(
        f"Signed clocks and both marginals checked. Local collar contrast {value['mean_collar_contrast']:.8f} nats, {value['simultaneous_99_interval']}."
    )
