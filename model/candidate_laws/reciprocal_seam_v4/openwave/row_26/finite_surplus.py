"""A finite fixed-volume sign test. The geometric premises are separate inputs."""

from itertools import product
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import patch_charge as pc

OUT = Path(__file__).with_suffix(".json")
ERROR = 0.0001


def decode(repeat, match, root=sqrt(7)):
    p = 3 - 4 * repeat
    symmetric = (2 * match + 0.5 - 2 * p) / 1.5
    high = (1 - symmetric) / 2 + root * (p - (1 - symmetric) / 2)
    return np.array([symmetric, 1 - symmetric - high, high])


def entropy(w):
    return float(-w @ np.log(w / pc.RANKS))


def read(w, branches, visits):
    rec = pc.compare(w, branches, visits)
    r, c = rec["repeat_at_16"], rec["measured_end_match"]
    z = decode(r, c)
    np.testing.assert_allclose(z, w, atol=1e-13, rtol=0)
    box = [decode(r + a, c + b) for a, b in product([-ERROR, ERROR], repeat=2)]
    assert np.min(box) > 0
    # Concave lower bound and the supporting plane at z.
    return dict(
        repeat_16=r,
        match_0_12=c,
        inferred=z.tolist(),
        entropy=entropy(z),
        min_entropy=min(map(entropy, box)) - 1e-13,
        max_entropy=max(float(-v @ np.log(z / pc.RANKS)) for v in box) + 1e-13,
    )


def excess_cap(h, floor):
    """Largest possible V/Vflat(R)-1, for mass nondecreasing to hR/2."""
    assert 0 < floor < 1 and 0 <= h <= 1 - floor
    split = h / (1 - floor)
    core = split**3 * (1 / sqrt(floor) - 1)

    def shell(t):
        u = sqrt(1 - h / t)
        return 3 * t * h / (u * (1 + u))

    return core + quad(shell, split, 1, epsabs=1e-14, epsrel=1e-13)[0]


def compactness(delta, floor):
    """Numerical lower bounds given fractional area loss and a floor for f."""
    assert 0 < delta < 1 and 0 < floor < 1
    excess = (1 - delta) ** (-1.5) - 1
    if excess > excess_cap(1 - floor, floor):
        raise ValueError("The proposed floor excludes the required volume")
    gain = sqrt(floor) * (1 + sqrt(floor))
    root = brentq(lambda h: excess_cap(h, floor) - excess, 0, 1 - floor)
    return dict(
        peak=1 - (1 - delta) ** 3,
        linear=gain * delta,
        integral=2 * gain * excess / 3,
        envelope=root,
    )


def run():
    visits = pc.a.layer_matrices()
    branches = list(pc.d.branches(pc.d.setup(visits)[0]))
    s, w = pc.prepare()
    uniform = pc.RANKS / 26
    high = (uniform @ pc.SPECTRUM) / pc.HIGH
    rival = 0.1 * uniform + 0.9 * np.array([1 - high, 0, high])
    ref = read(w, branches, visits)
    rows = {}
    for name, weight in [("uniform", uniform), ("same_adjacent", rival)]:
        obs = read(weight, branches, visits)
        dp = 4 * (ref["repeat_16"] - obs["repeat_16"])
        relative = float(weight @ np.log(weight / w))
        change = obs["entropy"] - ref["entropy"]
        assert abs(2 * s * dp - relative - change) < 1e-13
        rows[name] = dict(
            **obs,
            change=change,
            modular_change=2 * s * dp,
            relative_entropy=relative,
            relative_action_per_sweep=pi * dp,
            interval=[
                obs["min_entropy"] - ref["max_entropy"],
                obs["max_entropy"] - ref["min_entropy"],
            ],
        )
    return dict(
        source=pc.a.check_chart(),
        supplied_absolute_frequency_error=ERROR,
        reference=ref,
        **rows,
        geometry_control_only=dict(
            fractional_deficit=0.01, floor=0.81, bounds=compactness(0.01, 0.81)
        ),
        physical_area=None,
        proper_volume=None,
        exterior_mass=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
