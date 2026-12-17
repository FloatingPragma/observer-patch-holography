"""Predict unmonitored position, current and a second electric signal.

An observer gets its own terminal bit counts, clock labels and calibrated
noise ratio. No transmitter, detector answer or preparation label enters.
"""

import json
from math import erfc, sqrt

import numpy as np

from . import loop_certificate as proof
from . import split_compare as ports
from .registration import HERE, digest

INPUT = HERE / "loop_pulses.json"
PLAN = HERE / "loop_forecast.json"
NAMES = "ABCDEFGHIJPK"
LAST = 150
TRACK = 30
GRID = 2**36
ORDER = "GHJPKI"
PANELS = {"H": ("BDHI", "HPI", "HGIK"), "K": ("ACEFG", "GJK", "KIGH")}


def read():
    data = json.loads(INPUT.read_bytes())
    assert data["manifest_sha256"] == proof.fit()["manifest_sha256"]
    assert data["terminal_early"] == [list(row) for row in proof.schedule(LAST)]
    assert (
        data["trials"] == 2**30
        and data["sigma_over_bright"] == 0.25
        and data["threshold"] == 0.5
    )
    return data


def chart(data, listener):
    """Opposite ends of each contact, with only the cycle closure held."""
    earlier = json.loads(ports.FILE.read_bytes())
    assert earlier["manifest_sha256"] == data["manifest_sha256"]
    original, side, frame = PANELS[listener]
    _, first = ports.calibration(
        earlier["reports"][original], earlier["attempts_per_filter"]
    )
    table = {}
    for (i, j), counts in data["signed_filters"][side].items():
        scores = ports.score(counts, data["angle_trials"])
        ideal = ports.LEVELS[abs(scores[:, None] - ports.LEVELS).argmin(axis=1)]
        if abs(scores - ideal).max() > ports.STEP:
            raise ValueError("Unresolved loop angle")
        table[i + j], table[j + i] = ideal / 2, -ideal / 2
    xy = dict(zip(ports.NAMES, first, strict=True))
    for edge in ["GH", "IG"]:
        i, j = edge
        assert np.linalg.norm(xy[j] - xy[i] - table[edge]) < 1e-12
    for i, j in zip("HJP", "JPK", strict=True):
        xy[j] = xy[i] + table[i + j]
    error = np.linalg.norm(xy["I"] - xy["K"] - table["KI"])
    if error > 1e-12:
        raise ValueError("Last contact disagrees")
    x = np.array([xy[i] for i in NAMES])
    coords, basis = [], []
    for j in frame[1:]:
        v = xy[j] - xy[frame[0]]
        for k in basis:
            v = v - (v @ k) * k
        basis.append(v / np.linalg.norm(v))
    centred = x - xy[frame[0]]
    coords = centred @ np.array(basis).T
    assert abs(centred - coords @ basis).max() < 1e-12
    return coords


def reader():
    """Round one proposed solve and certify simultaneous component errors."""
    from flint import fmpz_mat

    m = proof.Detectors(LAST)
    scale = 4**LAST
    x = np.array(
        [scale * m.identity]
        + [m.question(t, s) * 4 ** (LAST - t) for t, s in proof.schedule(LAST)]
    )
    targets = np.array(
        [m.site(t, k) * 4 ** (LAST - t) for t in range(TRACK + 1) for k in range(9)]
    )
    a = x.astype(float) / float(scale)
    b = targets.astype(float) / float(scale)
    w = np.linalg.lstsq(a.T, b.T, rcond=None)[0].T
    assert abs(w).max() < 8
    z = np.rint(w * GRID).astype(np.int64)
    matrix = fmpz_mat(z.tolist()) * fmpz_mat(x.tolist()) - fmpz_mat(
        (GRID * targets).tolist()
    )
    residual = max(abs(int(i)) for i in matrix.entries())
    norm_sq = max(sum(int(i) ** 2 for i in row[1:]) for row in z)
    # Nine rows, at most twice the largest component per entry.
    assert residual * 18 * 10**7 < scale * GRID
    assert norm_sq < (5 * GRID) ** 2
    return z / GRID, {
        "operator_bound": 18 * residual / (scale * GRID),
        "weight_bound": sqrt(norm_sq) / GRID,
    }


def recover(record, attempts, weights):
    # Blank and unit distributions are N(0,1/16) and N(1,1/16).
    alpha = 0.5 * erfc(sqrt(2))
    input_table = (np.array(record) / attempts - alpha) / (1 - 2 * alpha)
    values = input_table @ weights[:, 1:].T + weights[:, 0]
    return values.reshape(len(record), TRACK + 1, 9)


def current(values):
    # In a layer only one contact meets a given holder. Positive
    # denotes net movement from the first letter to the second.
    edges = proof.fit()["layers"]
    return np.column_stack(
        [
            values[:, t + 1, ports.NAMES.index(j)] - values[:, t, ports.NAMES.index(j)]
            for t in range(TRACK)
            for i, j in edges[t % 5]
        ]
    )


def controls(values):
    # Reverse only I's orientation, and compare a fresh field sample
    # with zero. Blank is a fair coin.
    return 0.5 + (0.5 - 0.5 * erfc(2 * sqrt(2))) * (
        values[:, :, proof.G] - values[:, :, proof.I]
    )


def estimate(data):
    weights, cert = reader()
    result = {
        r: recover(data["unknown_preparations"][r], data["trials"], weights)
        for r in PANELS
    }
    return result, cert


def freeze():
    data = read()
    result, _ = estimate(data)
    size = 100000

    def encode(table):
        return np.rint(size * table).astype(int).tolist()

    return {
        "manifest_sha256": data["manifest_sha256"],
        "pulse_sha256": digest(INPUT),
        "angles_sha256": digest(ports.FILE),
        "scale": size,
        "stops": list(range(TRACK + 1)),
        "names": ports.NAMES,
        "predictions": {
            r: {
                "sites": encode(x),
                "net_current": encode(current(x)),
                "opposite": encode(controls(x)),
                "positions": encode(chart(data, r)),
            }
            for r, x in result.items()
        },
    }


if __name__ == "__main__":
    print(json.dumps(freeze(), indent=1))
