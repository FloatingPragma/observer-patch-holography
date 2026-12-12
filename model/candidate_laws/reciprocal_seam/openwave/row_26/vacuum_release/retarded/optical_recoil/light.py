"""Local propagation in the regular reference, with independent detector controls."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from ....operational_coarea.rotating_rim.return_area.angular import (
    Patch,
    collider,
    AXES,
)
from .....receipts import matches

HERE = Path(__file__).resolve().parent
DIRECTIONS = np.array([(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)])
VECTORS = DIRECTIONS @ AXES
SIDE = 16
H = 1 / 3
DURATION = 6


def light_tensor(response):
    return H / 2 * VECTORS.T @ np.diag(response) @ VECTORS


def read(stepper):
    # The largest recorded path traverses only six pitches. Keep it in
    # the central ordinary patch of the periodic calibration array.
    chart = Patch(SIDE, None)
    centre = np.array([SIDE // 2, SIDE // 2])
    stations = (np.vstack(([0, 0], DIRECTIONS)) + centre) @ [SIDE, 1]
    loops = chart.C[:, stations].toarray()
    histories = []
    # Displace against a different incoming field on each copy. The
    # simulation checks linear subtraction. The operator argument covers
    # arbitrary earlier sources and entanglement with the parked tag.
    for sign in (-1, 1):
        field = np.zeros((chart.C.shape[0], 3))
        b = np.zeros((chart.C.shape[1], 3))
        field[:] = sign * loops[:, 1, None] / 4 + loops[:, 2, None] / 8
        b[stations[4]] = sign * 0.5
        b[stations[5]] = -sign * 0.5
        assert not b.sum(axis=0).any()
        field[:, 0] -= loops[:, 0]
        field[:, 2] += loops[:, 0]
        advance = stepper(chart)
        series = []
        for i in range(DURATION):
            advance.step(field, b)
            u = (b[stations, 2] - b[stations, 0]) / 2
            assert np.max(abs(u - (b[stations, 1] - b[stations, 0]))) < 2e-14
            counts = np.rint(u * (3 * 9**i)).astype(int)
            np.testing.assert_allclose(counts, u * (3 * 9**i), atol=1e-9, rtol=0)
            series.append(counts.tolist())
        histories.append(series)
    assert histories[0] == histories[1]
    return histories[0]


def calculate():
    _, stepper, digests = collider()
    histories = read(stepper)
    readings = np.array(histories[0][1:]) / 3
    original = light_tensor(readings)
    np.testing.assert_allclose(original, np.eye(2) / 6, rtol=0, atol=1e-14)
    # Sensitivity check on the analysis only. A loss in a pair of
    # matched pulse coefficients produces a directional response.
    synthetic = readings.copy()
    synthetic[::3] *= 1 - 1 / 128
    changed = light_tensor(synthetic)
    ratio = changed[0, 0] / changed[1, 1]
    assert abs(ratio - 191 / 192) < 1e-14
    raw = (HERE / "readings.json").read_bytes()
    lengths = []
    for row in json.loads(raw)["rows"]:
        i, j = row["pos"]
        hops = max(abs(i), abs(j), abs(i + j))
        assert hops > 2 * DURATION + 4
        lengths.append(hops)
    return dict(
        collider=digests,
        work_sha256=sha256(raw).hexdigest(),
        nearest_hops=min(lengths),
        denominator=[3 * 9**i for i in range(DURATION)],
        returns=histories,
        measured_ratio="1",
        synthetic_ratio="191/192",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    data = calculate()
    if args.verify:
        assert matches(HERE / "light.json", data)
        print("Verified local pulse ratios and the directional control.")
    else:
        print(json.dumps(data, indent=2))
