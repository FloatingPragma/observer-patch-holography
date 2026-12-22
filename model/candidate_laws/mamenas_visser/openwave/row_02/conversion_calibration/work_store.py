"""Simulated zero-dwell optical conversion with a separately readable work store."""
import argparse
import json
from math import asin, atan2, cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_02.rest_reference.instrument import OSC, extract

SHOTS = 2**18
LEVELS = 3
STORAGE_RATE = OSC / 2
# Two stations, three frequency standards and two signed means per standard.
RADIUS = sqrt(2 * log(2 * 12 / 0.01) / SHOTS)


def calibrate(rate, rng):
    """Two Ramsey projections after one chart period on a known zero-phase input."""
    counts = [int(rng.binomial(SHOTS, (1 + q) / 2)) for q in (cos(rate), sin(rate))]
    x, y = (2 * n / SHOTS - 1 for n in counts)
    error = asin(sqrt(2) * RADIUS / np.hypot(x, y))
    center = atan2(y, x)
    return {"positive_x_y": counts, "interval": [center - error, center + error]}


def pulse(initial, occupied, blank, lower, upper, angle):
    """Rotate the occupied/dark/upper and clear/bright/lower modes reversibly."""
    a, b = np.zeros_like(initial), np.zeros_like(initial)
    a[1, :, 0, upper] = occupied
    b[0, :, 1, lower] = blank
    x, y = np.vdot(a, initial), np.vdot(b, initial)
    return (initial + ((cos(angle) - 1) * x - sin(angle) * y) * a
            + (sin(angle) * x + (cos(angle) - 1) * y) * b)


def measure(occupied, blank, before, lower, upper, angle, rng):
    # Sector, orbital component, optical number, work-store level.
    initial = np.zeros((2, 3, 2, LEVELS), complex)
    initial[1, :, 0, before] = occupied
    final = pulse(initial, occupied, blank, lower, upper, angle)
    np.testing.assert_allclose(pulse(final, occupied, blank, lower, upper, -angle), initial,
                               atol=1e-13, rtol=0)
    probabilities = (abs(final)**2).sum(axis=1)
    np.testing.assert_allclose(probabilities.sum(), 1, atol=1e-13, rtol=0)
    draws = rng.multinomial(SHOTS, probabilities.ravel()).reshape(probabilities.shape)
    return [{"material": int(s), "photons": int(p), "before": before, "after": int(k),
             "count": int(draws[s, p, k])} for s, p, k in zip(*draws.nonzero())]


def acquire():
    digest, contrast, stocks = extract()
    stations = []
    for seed in (270031, 270041):
        rng = np.random.default_rng(seed)
        calibration = {k: calibrate(f, rng) for k, f in
                       (("optical", OSC), ("0_to_1", STORAGE_RATE), ("1_to_2", STORAGE_RATE))}
        # A separate optical load exchanges one quantum for two store rungs.
        # Prepare the store at level zero and read the optical and store outputs jointly.
        load = np.zeros((2, LEVELS))
        load[1, 0], load[0, 2] = cos(pi / 4), sin(pi / 4)
        load_counts = rng.multinomial(SHOTS, (load**2).ravel()).reshape(load.shape)
        calibration["known_load"] = {"photons_before": 1, "store_before": 0,
                                     "counts_by_photons_and_store_after": load_counts.tolist()}
        ports = {}
        for port, (neighbor, _, _, _, occupied, blank) in stocks.items():
            panels = {}
            for name, before, lower, upper, angle in (
                ("one_rung", 1, 0, 1, pi/4), ("two_rungs", 2, 0, 2, pi/4),
                ("empty_store", 0, 0, 1, pi/4), ("pulse_off", 1, 0, 1, 0),
            ):
                panels[name] = measure(occupied, blank, before, lower, upper, angle, rng)
            ports[port] = {"clear_neighbor": neighbor, "records": panels}
        stations.append({"seed": seed, "calibration": calibration, "ports": ports})
    return {"source_sha256": digest, "source_contrast": contrast, "shots_per_setting": SHOTS,
            "stations": stations}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = json.dumps(acquire(), indent=2) + "\n"
    if args.output:
        args.output.write_text(output)
    else:
        print(output, end="")
