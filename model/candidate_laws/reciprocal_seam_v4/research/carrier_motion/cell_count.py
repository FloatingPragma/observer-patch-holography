"""Report exposure from a single crossing on the existing 1235 five-stop comparison."""

import json
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

from . import axis_checks as checks

ROOT = Path(__file__).parent
MANIFEST = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
# Each trial uses one cell assignment throughout. The reference is at site 3.
CELLS = {3: "1237", 2: "2347", 4: "2345"}
OTHER = {3: "1237", 2: "2357", 4: "2567"}


def exposure(p):
    """Condition on an initial 7. Include both home reports at 60 and 69."""
    r = 1 - p
    edge = p**4 * r**3
    middle = p**2 * r**4 * (1 + r**2)
    return np.array([2 * edge + middle, edge, middle, edge])


def counts(words):
    """Report index is (k,site) = (3,3), (2,2), (2,3), (2,4)."""
    full = words.reshape((7,) * 5)
    den = full[6].sum()
    paths = full[6, 6, :, :, 6] / den
    return den, paths.sum(), np.r_[paths[:, 2].sum(), paths.sum(axis=1)[1:4]]


def geometry(points, cells):
    x = np.asarray(points)
    return {
        str(i): float(ConvexHull(x[[int(j) - 1 for j in code]]).volume)
        for i, code in cells.items()
    }


def check_arm(launch, rates, unit):
    # Reuse the independent full monitored replay, without applying the
    # stair-step correction to the calculated transition law itself.
    den, matched, got = counts(checks.arrivals(launch))
    assert den > 0.1
    assert np.allclose(got, rates, atol=2e-12, rtol=0)
    corrected = got / rates
    return {
        "condition_57": float(den),
        "joint_return_given_start": float(matched),
        "raw_given_start": got.tolist(),
        "uncorrected_growth_in_reference_cells": float(sum(got[1:]) / got[0]),
        "corrected_C3_C4": [float(unit * corrected[0]), float(unit * corrected.sum())],
        "inferred_volume": float(unit * sum(corrected[1:])),
    }


def report():
    d = json.loads((ROOT / "axis_bulk.json").read_text())
    assert d["source"]["manifest_sha256"] == MANIFEST
    first, second = d["panels"]
    p = first["predictions"]["ash"]["unmonitored"][1][2]
    rates = exposure(p)
    assert min(rates) > 0.0078
    x = np.array(first["ruler"]["points"])
    y = np.asarray(second["ruler"]["points"])
    unit = abs(np.linalg.det(x[[1, 2, 6]] - x[0])) / 6
    launches = checks.t.launches()
    arms = {key: check_arm(launches[key], rates, unit) for key in ("ash", "oak")}
    test = geometry(y, CELLS)
    bad = geometry(y, OTHER)
    # Bounds on total corrected count error per sampled rate error.
    return {
        "source": d["source"],
        "pilot": first["observer"],
        "check": second["observer"],
        "p": p,
        "slot_order": [[3, 3], [2, 2], [2, 3], [2, 4]],
        "rates": rates.tolist(),
        "equalizer": (min(rates) / rates).tolist(),
        "response_error_factor": float(sum(1 / rates[1:])),
        "reference": unit,
        "cells": CELLS,
        "other_cells": OTHER,
        "arms": arms,
        "independent_volumes": test,
        "other_volumes": bad,
        "total_target": sum(test.values()),
        "other_target": sum(bad.values()),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
