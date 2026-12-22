"""Predict free distant arrivals using only previously measured clocks and link readouts."""

import argparse
import hashlib
import json
import math

import numpy as np
from model.executable_model import federation
from . import calibration, motion
from .measure import HERE
from ..acquire import store_or_check


def check_propagation(car, edges, local_rest, g, source, far, predicted):
    """Independent edge-wise Taylor action, with norm of each scaled step at most one."""
    a, b = np.array(edges).T
    degree = np.bincount(np.r_[a, b], minlength=car.n)
    diagonal = g * degree / 2 - local_rest * (car.degree - degree)
    width = 6 * abs(g) + abs(local_rest)
    wave = np.zeros(car.n, complex)
    wave[source] = 1
    previous = 0
    total_steps = 0
    for t, prob in zip(motion.FREE, predicted, strict=True):
        steps = math.ceil((t - previous) * width)
        if steps:
            dt = (t - previous) / steps
            for _ in range(steps):
                term = wave
                updated = wave.copy()
                for j in range(1, 17):
                    acted = diagonal * term
                    # Both endpoints and all repeated incident contributions are retained.
                    np.add.at(acted, a, -g * term[b] / 2)
                    np.add.at(acted, b, -g * term[a] / 2)
                    term = (-1j * dt / j) * acted
                    updated += term
                wave = updated
        total_steps += steps
        assert math.expm1(total_steps * math.e / math.factorial(17)) < 3e-12
        assert abs(abs(wave[far]) ** 2 - prob) < 1e-10
        previous = t


def run():
    paths = [HERE / f for f in ("records.json", "clocks.json")]
    raw, clocks = [json.loads(p.read_bytes()) for p in paths]
    cal = calibration.calibrate(raw, clocks)
    predicted = {}
    for key, board in raw["boards"].items():
        cells, _ = map(int, key.split("_"))
        car = federation({20: 0, 80: 1}[cells])
        x, _ = board["arm"]
        far = board["far"]
        predicted[key] = {}
        for q, reader in board["readers"].items():
            meter = cal["boards"][key][q]
            g, local_rest = meter["exchange"], meter["rest_per_link"]
            graphs = reader["standards"]["exchange_graphs"]
            masks = {}
            for label, record in graphs.items():
                assert record["links"] == len(car.seams)
                assert record["minimum_margin"] == raw["scout_starts"] // 2
                closed = {tuple(e) for e in record["shut"]}
                edges = [e for e in car.seams if e not in closed]
                assert len(edges) + len(closed) == record["links"]
                result = motion.clock_geometry_prediction(
                    car, edges, 6 * local_rest, g, x, far
                )
                check_propagation(car, edges, local_rest, g, x, far, result)
                masks[label] = [round(p, 13) for p in result]
            predicted[key][q] = masks
    return dict(
        inputs_sha256={
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths
        },
        times=raw["free"],
        pure_mask_arrival_probabilities=predicted,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    store_or_check(HERE / "forecast.json", run(), parser.parse_args().write)
    print(
        "Verified distant-arrival forecasts reconstructed from the ordinary clocks and link surveys."
    )
