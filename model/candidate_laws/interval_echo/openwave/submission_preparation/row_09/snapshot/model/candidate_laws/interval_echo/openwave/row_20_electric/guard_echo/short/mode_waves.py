"""Read the released mode's clock and its spatial phase on separate copies."""

import argparse
from hashlib import sha256
from itertools import product
import json
from math import acos, asin, cos, log, sin, sqrt
from pathlib import Path

import numpy as np

from ....row_09_neutral.critical_emission import apparatus
from ... import experiment, schedule
from .. import verify


HERE = Path(__file__).resolve().parent
SHOTS = 2**42
RADIUS = sqrt(log(2 * 64 / .01) / (2 * SHOTS))
SEED = 98234


def spatial_read(guide, rng):
    # The planted one-mode word is the word recognized by the release analyzer.
    signal = guide.modes[:, 0]
    vac = guide.c
    one = vac + 2 * np.imag(np.outer(signal, signal.conj()))
    center = guide.n // 2
    counts = []
    signed = []
    for i in range(center - 1, center + 2):
        marks = []
        for row in (one, vac):
            p = (1 + row[2 * i, 2 * center + 1]) / 2
            mark = int(rng.binomial(SHOTS, p))
            marks.append([mark, SHOTS - mark])
        counts.append(marks)
        signed.append((-1.0)**(i - center) * 2 * (marks[0][0] - marks[1][0]) / SHOTS)
    signed = np.asarray(signed)
    signed *= np.sign(signed[1])
    assert signed[1] > 4 * RADIUS
    # Each signed contrast is the difference of two independent binary means.
    ratio_range = [(a + c) / (2 * b) for a, b, c in
                   product(*(tuple(x + y for y in (-4 * RADIUS, 4 * RADIUS)) for x in signed))]
    q_lo, q_hi = min(ratio_range), max(ratio_range)
    assert -1 < q_lo < q_hi < 1
    return {
        "spatial_binary_counts_child_then_vacuum": counts,
        "orientation_string_center_dimer": center,
        "cosine_ratio_interval": [q_lo, q_hi],
        "spatial_wave_number_interval": [acos(q_hi), acos(q_lo)],
    }


def temporal_read(guide, elapsed, rng):
    # Compare the two restored calibrated words with the whole-cycle clock.
    # The interference phase is the independently determined unitary response.
    line = guide.modes[:, 0] / sqrt(2)
    phase = float(-np.angle(np.vdot(line, guide.r @ line)))
    read = experiment.phase_reader(phase, rng, schedule.CYCLES)
    value, uncertainty = read["energy"], read["simultaneous_error"]
    read["clock_frequency_interval"] = [(value - uncertainty) / elapsed,
                                        (value + uncertainty) / elapsed]
    return read


def forecast(wavenumber, angles, elapsed):
    a, b = angles
    m = abs(a - b)
    z0 = sin(m / 2)**2
    weight = sin(a) * sin(b)
    lo, hi = (z0 + weight * sin(k / 2)**2 for k in wavenumber)
    frequency = [2 * asin(sqrt(v)) / elapsed for v in (lo, hi)]
    curvature = weight / elapsed**2 * ((m / sin(m)) if m else 1)
    allowance = wavenumber[1]**4 / elapsed**2 * (
        weight / (12 * (1 - z0)) + weight**2 / (8 * (1 - hi)**2)
    )
    return {
        "no_fit_clock_frequency_interval": frequency,
        "squared_frequency_taylor_error_upper": allowance,
        "rest_phase_frequency": m / elapsed,
        "small_wave_squared_speed": curvature,
    }


def replay_records():
    release = HERE / "results.json"
    saved = json.loads(release.read_bytes())
    rng = np.random.default_rng(SEED)
    panels = {}
    full = saved["panels"]["1"]
    for duty, condition in saved["panels"].items():
        entry = {}
        elapsed = condition["physical_bench_full_elapsed_period"]
        angles = condition["calibrated_two_layer_angles"]
        for length, record in condition["finite_guide_records"].items():
            guide = apparatus.Guide(int(length), "native" if duty == "1" else "half", 1)
            spatial = spatial_read(guide, rng)
            temporal = temporal_read(guide, elapsed, rng)
            wavenumber = spatial["spatial_wave_number_interval"]
            line = forecast(wavenumber, angles, elapsed)
            measured = temporal["clock_frequency_interval"]
            expected = line["no_fit_clock_frequency_interval"]
            assert max(measured[0], expected[0]) <= min(measured[1], expected[1])
            if duty != "1":
                foil = forecast(wavenumber, full["calibrated_two_layer_angles"], elapsed)
                assert foil["no_fit_clock_frequency_interval"][1] < measured[0]
            else:
                assert len(record["arms"]["parent"]["eligible_positive_phase_frequencies"]) == 1
            entry[length] = {
                "physical_guide_rails": record["physical_guide_rails"],
                "complete_clock_period": elapsed,
                "spatial_read": spatial,
                "temporal_read": temporal,
                "independent_pulse_prediction": line,
            }
        panels[duty] = entry
    return {
        "parent_release_record_sha256": sha256(release.read_bytes()).hexdigest(),
        "seed": SEED,
        "initial_copies_per_spatial_read": SHOTS,
        "panels": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = replay_records()
    args = parser.parse_args()
    path = HERE / "mode_waves.json"
    if args.write:
        with path.open("x") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
    else:
        verify.compare(json.loads(path.read_bytes()), result)
    for d, entry in result["panels"].items():
        for n, row in entry.items():
            print(d, n, row["spatial_read"]["spatial_wave_number_interval"],
                  row["temporal_read"]["clock_frequency_interval"])


if __name__ == "__main__":
    main()
