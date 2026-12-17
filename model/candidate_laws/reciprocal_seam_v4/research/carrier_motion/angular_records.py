"""Single-arm angular measurements, with no pair records or fitted locations."""

import argparse
import json
from math import sqrt

import numpy as np

from ..conformal_path.sky import channels
from . import arrival_source, collision_paths, kinematic_source
from . import collision_source as source
from . import colour_aperture as ca
from .registration import HERE, digest

FILE = HERE / "angular_records.npz"
META = HERE / "angular_records.json"
ORDERS = (6, 12, 24, 48)
GRID = 10**10


def settings(order):
    _, rays = channels(order)
    # The two level projection calibrated by the same two booked ports.
    # Positive y is the imaginary part of the upper off-diagonal entry.
    rotations = []
    for _, x, y, z in rays:
        v = np.array([sqrt((1 + z) / 2), (x - 1j * y) / sqrt(2 * (1 + z))])
        rotations.append(ca.analyzer(v))
    return np.stack(rotations)


def branches(group, attenuate):
    # Terminal detector reads one randomly selected D or F wire.
    # All six preparation alternatives reach the same analyzer.
    path, ranks = group
    plant = source.sector(path, ranks, [1] * 7)
    waves = [arrival_source.at_source(plant, site, 7, path) for site in (4, 0)]
    transmit = np.eye(2)
    if attenuate:
        transmit = source.accepted(path[6:4:-1], 2 * np.pi / 3)
    result = []
    for case in kinematic_source.CASES:
        for stop in (3, 7):
            arms = []
            for term, panel in zip(waves, case, strict=True):
                alternatives, prob = kinematic_source.branches(term, panel)
                for wave, p in zip(alternatives, prob, strict=True):
                    # Independent half weights for choice of contact and tap.
                    arms.extend(sqrt(p / 4) * transmit @ wave[stop, i] for i in (3, 5))
            result.append(np.stack(arms))
    return np.stack(result)


def read():
    links = collision_paths.read()
    inputs = [branches(group, i == 1) for i, group in enumerate(links["arms"])]
    data = {}
    for order in ORDERS:
        turns = settings(order)
        rows = []
        for a in inputs:
            y = np.einsum("kij,abj->akib", turns, a, optimize=True)
            p = np.sum(abs(y) ** 2, axis=-1)
            assert p.min() > 0 and p.sum(axis=-1).max() < 1
            rows.append(np.rint(GRID * p).astype("<u4"))
        data[str(order)] = np.stack(rows)
    return data


def meta():
    return {
        "manifest_sha256": collision_paths.read()["manifest_sha256"],
        "links_sha256": digest(collision_paths.FILE),
        "records_sha256": digest(FILE),
        "orders": list(ORDERS),
        "grid": GRID,
        "arms": ["left", "right_filtered"],
        "stops": [f"{i}.{n}" for i in range(9) for n in (3, 7)],
        "answers": ["positive", "negative"],
        "missing": "grid less the sum of the two frequencies",
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    data = read()
    if ap.parse_args().verify:
        assert json.loads(META.read_bytes()) == meta()
        with np.load(FILE, allow_pickle=False) as saved:
            for key, value in data.items():
                assert abs(saved[key].astype(int) - value).max() <= 1
    else:
        np.savez_compressed(FILE, **data)
        META.write_text(json.dumps(meta(), indent=2) + "\n")
