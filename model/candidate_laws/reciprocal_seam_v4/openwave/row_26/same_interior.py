"""Two static extensions of exactly the same source and a constant-lapse control."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import exp, log, sqrt
from pathlib import Path

from scipy.integrate import quad

from . import rim_tide

OUT = Path(__file__).with_suffix(".json")
HALT = 7 / 4


def guarantees():
    # ln(7/4) in (1/2, .56), ln 2 < .694, using the atanh series.
    for v, cap in [(F(3, 11), F(56, 100)), (F(1, 3), F(694, 1000))]:
        partial = sum(2 * v**i / i for i in range(1, 12, 2))
        assert F(1, 2) < partial < partial + 2 * v**13 / (13 * (1 - v * v)) < cap
    u, y = F(65, 10000), F(98, 100)
    t, a = F(694, 1000), F(56, 100)
    assert y * y < 1 - 2 * F(17, 1000)
    early = u * (4 * (F(3, 4) - a) - F(3, 4) * a / y**2)
    assert early > F(209, 10**5)
    cold = u * (2 * t / (3 * y * (1 + y)) - (1 - t))
    warm = u * (F(1, 3) - a / (2 * y * y))
    error = F(5, 3) * F(1, 10**4)
    assert cold < F(-439, 10**6) < -error < 0 < error < F(271, 10**6) < warm
    assert u * (1 - t) > F(198, 10**5)
    assert u * (4 * (1 - t) - a / (y * y)) > F(416, 10**5)
    return dict(
        vacuum_H_upper=-0.000439,
        both_controls_H_lower=0.000271,
        L_T_error_each=0.0001,
        same_u_length_gap_lower=0.00198,
        same_u_round_trip_gap_lower=0.00416,
        same_u_round_trip_gap_1p75_lower=0.00209,
    )


def annulus(u, branch, x):
    """Return m=GM/R, lapse in rim units, R times inward release acceleration."""
    assert 1 <= x <= 2 and 0 < u < 0.017
    if branch == "vacuum":
        return u, sqrt((1 - 2 * u / x) / (1 - 2 * u)), u / x**2
    if branch == "constant":
        return u * x, 1.0, 0.0
    assert branch == "matched"
    beta = u / (1 - 2 * u)
    a = log(HALT)
    t = min(a, log(x))
    return u * x, exp(beta * t * (1 - t / (2 * a))), u * (1 - t / a) / x


def survey(u, branch):
    def sample(x):
        m, lapse, _ = annulus(u, branch, x)
        return 1 / sqrt(1 - 2 * m / x), lapse

    length = quad(lambda x: sample(x)[0], 1, 2)[0]
    half = quad(lambda x: sample(x)[0] / sample(x)[1], 1, 2, points=[HALT])[0]
    return dict(
        length=length,
        half_echo=half,
        half_echo_1p75=quad(lambda x: sample(x)[0] / sample(x)[1], 1, HALT)[0],
        H=half - (2 * length + 1) / 3,
        clock_ratio=sample(2)[1],
        Rj_at_1_1p75_2=[annulus(u, branch, x)[2] for x in [1, HALT, 2]],
    )


def read():
    paths = [rim_tide.OUT, rim_tide.source.OUT]
    record, ref = [json.loads(p.read_bytes()) for p in paths]
    hashes = {p.name: sha256(p.read_bytes()).hexdigest() for p in paths}
    assert record["inputs"][paths[1].name] == hashes[paths[1].name]
    assert record["source"] == ref["source"]
    assert record["fraction"] == ref["fraction"] == 0.01
    lo, hi = record["conditional_GM_over_R"]
    u = record["synthetic"]["GM_over_R"]
    assert 0.0065 < lo < u < hi < 0.0171
    # Interior-only upper bound u <= J - J²/2.
    assert (
        abs(hi - ref["conditional_no_offset"]["J_upper"]) < 1e-12
        and hi - hi**2 / 2 < 0.017
    )
    return dict(
        source=record["source"],
        inputs=hashes,
        fraction=record["fraction"],
        nominal_u=u,
        conditional=guarantees(),
        synthetic={key: survey(u, key) for key in ("vacuum", "matched", "constant")},
        measured_radial_length=None,
        measured_echo=None,
        measured_pull=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
