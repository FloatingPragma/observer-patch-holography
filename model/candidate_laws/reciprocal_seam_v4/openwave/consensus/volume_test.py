"""Can one stationary regional source reproduce all three modular slopes?"""

from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli
from ...source import check_chart
from . import local_duration as local

a, d = local.a, local.d
LOW = (1 - 1 / sqrt(7)) / 2
HIGH = 1 - LOW
RANK = np.array([10, 8, 8])
PRICE = np.array([0, LOW, HIGH])


def infer(repeat, agree):
    p = 3 - 4 * repeat
    m = (24 * agree - 16 + 20 * p) * 2 / 21
    high = (p - LOW * m) * sqrt(7)
    return p, np.array([1 - m, m - high, high])


def measure(weights, branches, visits):
    rho = sum(w * u for w, u in zip(weights, branches, strict=True))
    first, second = visits
    repeat = d.repeat(rho, first)
    agree = local.binary(rho, second @ first)
    p, measured = infer(repeat, agree)
    np.testing.assert_allclose(measured, weights, atol=4e-14, rtol=0)
    # Independent launch comparison at 0 and 12.
    same, _ = local.comparisons(rho)
    np.testing.assert_allclose(
        same, (1 - 1.5 * sum(measured[1:]) + 2 * p) / 2, atol=4e-14
    )
    for j in (0, 1):
        np.testing.assert_allclose(
            a.pair(rho, j), p * a.ODD / 3 + (1 - p) * a.EVEN / 6, rtol=0, atol=1e-14
        )
    logs = -np.log(measured / RANK)
    return dict(
        repeat_at_16=repeat,
        agreement_at_16=agree,
        equal_at_ends=same,
        inferred_weights=measured.tolist(),
        odd=p,
        entropy_centre=float(logs @ measured),
        centre_slopes=(logs[1:] - logs[0]).tolist(),
        end_slope=log((1 - p) / (2 * p)),
    )


def read(mounted=False):
    check_chart(mounted)
    raw = Path(__file__).with_name("overlap_rank.json").read_bytes()
    src = json.loads(raw)
    assert src["comparisons"][-1]["draws"] == 19
    g = src["g"]
    assert abs(g - pi / 4) < 1e-13
    visits = a.layer_matrices()
    branches = tuple(d.branches(d.setup(visits)[0]))
    direction = np.array([HIGH - LOW, -HIGH, LOW])
    ref = np.array([190, 8, 8]) / 206
    trials = [measure(ref + t * direction, branches, visits) for t in (-0.05, 0, 0.05)]
    assert abs(trials[1]["odd"] - src["comparisons"][-1]["odd"]) < 1e-14
    beta = 3
    weights = RANK * np.exp(-beta * PRICE)
    control = measure(weights / sum(weights), branches, visits)
    # Inverse moment control. Positions measured in link fractions from the end.
    u = control["end_slope"] / (pi * g)
    v = beta / (2 * pi * g)
    centre = (1 - u + v) / 2
    shift = sqrt(1 - u - centre**2)
    return dict(
        **{k: src[k] for k in ("release", "seed", "manifest_sha256", "holders", "g")},
        overlap_rank_sha256=sha256(raw).hexdigest(),
        steps=[-0.05, 0, 0.05],
        fixed_pair=trials,
        centre_slope=float(direction[1:] @ trials[1]["centre_slopes"]),
        asymmetric_control=control,
        proposed_equal_mass_positions=[centre - shift, centre + shift],
        measured_proper_volume=None,
        measured_stress_profile=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
