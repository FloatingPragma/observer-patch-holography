"""Transfer a cadence-resolved line to a separate tap with held-out sample spacing."""

import argparse
from copy import deepcopy
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from ..finite_pulse import STEP
from ..layer2_receiver.native_line import MANIFEST, RELEASE, choose_layout, require
from ..spatial_carrier import prepare_wave, source

HERE = Path(__file__).resolve().parent
N = 20


def acquire(chart, state, weights, seam, wanted):
    parked, stocks, routes, _ = state
    field = prepare_wave(chart, parked, stocks, routes, weights) if weights else deepcopy(parked)
    records = {}
    for tick in range(1, N + 1):
        if tick in wanted:
            before = field.read(*seam)
        field.step(STEP)
        if tick in wanted:
            after = field.read(*seam)
            records[tick] = {"before": before, "after": after, "increment": after - before}
    require(field.divergence() == parked.divergence(), "The free update changed charge")
    return records


def subtract(arm, parked):
    require(arm.keys() == parked.keys(), "Parked reader used a different cadence")
    return {n: rec["increment"] - parked[n]["increment"] for n, rec in arm.items()}


def parameters(spacing):
    a, variance = Q(4, 3), Q(2, 81)
    if spacing == 1:
        return a, a, variance
    if spacing == 2:
        # S₂=S²−2. The retained line goes to a²−2 and the two nuisance
        # roots go to a²+variance−2 ± 2a*sqrt(variance).
        return a*a-2, a*a+variance-2, 4*a*a*variance
    raise ValueError("Unregistered sampling interval")


def project(xs, spacing):
    target, side, spread_sq = parameters(spacing)
    norm = (target - side)**2 - spread_sq
    require(norm != 0, "The retained line aliases another branch")
    result = {}
    for n, y in xs.items():
        if all(n + d*spacing in xs for d in (-2, -1, 1, 2)):
            outer = xs[n-2*spacing] + xs[n+2*spacing]
            inner = xs[n-spacing] + xs[n+spacing]
            result[n] = (outer - 2*side*inner + (2+side*side-spread_sq)*y)/norm
    return result


def projection_error_gain(spacing):
    target, side, spread_sq = parameters(spacing)
    numerator = 2 + 4*abs(side) + abs(2+side*side-spread_sq)
    return numerator/abs((target-side)**2-spread_sq)


def phase(word, spacing):
    marks = []
    for n, x in word.items():
        if x and n-spacing in word and n+spacing in word:
            marks.append((word[n-spacing]+word[n+spacing])/(2*x))
    require(marks and len(set(marks)) == 1, "Inconsistent or invisible phase")
    return marks[0]


def run(archive):
    chart, faces, _, taps, wiring_sha = choose_layout(archive)
    state = source(chart)
    first, remote = taps
    low = set(range(1, 8))
    even = set(range(2, N+1, 2))
    every = set(range(1, N+1))
    mark = {faces[0]: 1}
    local_park = acquire(chart, state, {}, first, low)
    local_raw = acquire(chart, state, mark, first, low)
    local = project(subtract(local_raw, local_park), 1)
    cosine = phase(local, 1)
    require(set(local)=={3,4,5} and cosine==Q(2,3), "Left calibration changed")
    # Held trace predicted from the local line on a mirror-odd eigenvector
    # and its measured recurrence. The far tap is not used to fit anything.
    forecast = {3:-local[3], 4:-local[4]}
    for n in range(5, N+1):
        forecast[n] = 2*cosine*forecast[n-1]-forecast[n-2]
    held = {}
    for label, steps, spacing, setting in (
            ("remote_all_kicks", every, 1, mark),
            ("remote_even_kicks", even, 2, mark),
            ("central_only_control", every, 1, {faces[1]:1})):
        blank = acquire(chart, state, {}, remote, steps)
        sent = acquire(chart, state, setting, remote, steps)
        contrast = subtract(sent, blank)
        line = project(contrast, spacing)
        require(bool(line), "The filter returned no complete window")
        expected = {n: Q(0) if label=="central_only_control" else forecast[n] for n in line}
        require(line == expected, f"Held spectral line did not match: {label}")
        if label=="central_only_control":
            require(any(contrast.values()) and not any(line.values()), "Dark-line control was not sensitive")
            local_phase = None
        else:
            local_phase = phase(line, spacing)
            require(local_phase == (cosine if spacing==1 else 2*cosine**2-1),
                    "Changing the sampling cadence disagreed with the same-line forecast")
        held[label] = {"raw_launched": sent, "raw_parked": blank,
                       "one_line_projected_and_held_prediction": line,
                       "phase_cosine_per_retained_interval": local_phase,
                       "held_line_comparisons": len(line)}
    return {"release": RELEASE, "manifest_sha256": MANIFEST, "wiring_sha256": wiring_sha,
            "design_sha256":sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "scope": "Fixed-clock-coordinate native flux contrast on three commissioned faces, not an optical wavelength.",
            "source_near_and_far_receiver_rims": taps,
            "source_open_face":chart.faces[faces[0]],
            "raw_source_near_first_seven":local_raw,
            "raw_source_near_parked":local_park,
            "source_near_projected_first_three":local,
            "source_near_cosine_per_field_update":cosine,
            "worst_case_line_value_error_per_unit_contrast_error": {
                "all_kicks":projection_error_gain(1), "even_kicks":projection_error_gain(2)},
            "held":held, "independent_proper_clock_readings":None}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(args.archive), default=str, indent=2, allow_nan=False)+"\n"
    path = HERE / "line-transfer.json"
    if args.verify:
        require(result==path.read_text(), "Different held line receipt")
        print("Verified the separate receiver, skipped-kick and dark-line comparisons.")
    else:
        path.write_text(result)
