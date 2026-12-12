"""Signed unit circulation and calibrated magnetic difference at three faces."""

from pathlib import Path
import argparse
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.release.mesh import (
    U,
)

HERE = Path(__file__).resolve().parent


def pulse(start, stop, steps=39):
    # The difference of the two opposite writes, divided by two.
    # B_1 = -L e_start/3. Axial coordinates, vertical offset (-1,2).
    size = 2 * steps + 7
    launch = np.zeros((size, size))
    launch[steps + 3, steps + 3] = 1

    def lap(v):
        return sum(np.roll(v, d, (0, 1)) for d in U) - 6 * v

    indices = np.array(stop) - start + steps + 3
    assert np.all((indices >= 0) & (indices < size))

    def read(v):
        return v[indices[:, 0], indices[:, 1]]

    past = launch * 0
    present = lap(launch) / 3
    bins = [read(past), read(present)]
    for _ in range(1, steps):
        past, present = present, 2 * present - past + lap(present) / 9
        bins.append(read(present))
    return np.array(bins).T


def data():
    flank = np.array([-1, 2])

    def receivers(r):
        return [np.array([r, 0]) + k * flank for k in (0, 1, -1)]

    signal = pulse([42, 0], receivers(55))
    longer = pulse([42, 0], receivers(56))
    displaced = pulse([42, 0] + flank, receivers(55))
    bypass = pulse([42, 0] + 3 * flank, receivers(55) + 3 * flank)
    return {
        k: dict(
            trace=v.tolist(),
            peak=np.argmax(abs(v), axis=1).tolist(),
            bearing_contrast=float(np.max(abs(v[1] - v[2]))),
        )
        for k, v in [
            ("radial", signal),
            ("bypass", bypass),
            ("extra_pitch", longer),
            ("turned", displaced),
        ]
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = data()
    if parser.parse_args().verify:
        assert result == json.loads((HERE / "flash.json").read_text())
        print("Verified the differential pulse and detector controls.")
    else:
        print(json.dumps(result, indent=2))
