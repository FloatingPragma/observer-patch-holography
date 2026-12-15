"""Integrate the six pre-contact odd rates on a common angle sweep."""

import json
from pathlib import Path

import numpy as np

from . import guide_entropy as regions

g = regions.g
a = g.a
OUT = Path(__file__).with_suffix(".json")


def integrate(order=32):
    """One row per contact, one column per continuously tracked mode."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    work = np.zeros((6, 7))
    for node, weight in zip(nodes, weights, strict=True):
        angles = a.ANGLES * ((node + 1) / 2)
        _, modes, _ = a.modes(angles=angles)
        rates, _ = a.replay(modes, angles)
        work += weight * (np.pi / 4) * rates
    # The diagonal cofactors in test_edge_work give exact equality in
    # each class. Pool roundoff near the double root at angle zero.
    work[[0, 5]] = work[[0, 5]].mean(0)
    work[1:5] = work[1:5].mean(0)
    return work


def readings():
    keys = [(8, h) for h in g.STILL]
    # Slopes from the actual stationary launch pairs before quiet dilution.
    arms = {name: g.simulate(rho, keys) for name, rho, steady in g.cases() if steady}
    slopes = np.stack([8 * (arms[u + "+1"] - arms[u + "-1"]) for u in "XY"], axis=1)
    return g.still_map()[2][:, 1:] @ slopes


def leaves_first():
    # Aggregate of four leaf shares when their contacts are brought up first.
    w = 2 * np.arctan2(3, 4 + np.array([1, -1]) * np.sqrt(7))
    return np.r_[0, 0, 0, np.repeat(w, 2)]


def receipt():
    w = integrate()
    weights = readings()
    omega = a.modes()[0]
    scale = 10**9

    def pack(x):
        return np.rint(scale * x).astype(np.int64).tolist()

    return dict(
        manifest_sha256=a.DATA["manifest_sha256"],
        edges=list(a.EDGES),
        unit="relative radians per four writes, integer entries divided by scale",
        scale=scale,
        phase=pack(omega),
        shared_ramp=pack(w),
        slope_order=["X/7", "Y/7"],
        shared_slopes=pack(w @ weights),
        staged_inner_sum_slopes=pack((omega - leaves_first()) @ weights),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
