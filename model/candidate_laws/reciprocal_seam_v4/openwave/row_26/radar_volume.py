"""Volume change of the same radar region. All new clocks are controls."""

from fractions import Fraction as F
import json
from math import comb
from pathlib import Path

from . import dimension_volume as d

OUT = Path(__file__).with_suffix(".json")
STEPS = 256
SHELLS = 8
L = F(3, 8)


def bump(u):
    return u**2 * (1 - u**2) ** 3


def volume(sign):
    # Integrate 3 u^2 [1+s u^2 (1-u^2)^3]^3 on the unit interval.
    return sum(
        F(3 * comb(3, j) * sign**j * comb(3 * j, k) * (-1) ** k, 3 + 2 * j + 2 * k)
        for j in range(4)
        for k in range(3 * j + 1)
    )


def sample(sign, n):
    return [1 + sign * bump(F(2 * i + 1, 2 * n)) for i in range(n)]


def bounds(rates, err, Lip=L):
    """Integrate lower and upper Lipschitz envelopes within each shell."""
    h = F(1, 2 * len(rates))
    answers = []
    for s in (-1, 1):
        total = 0
        for i, rate in enumerate(rates):
            u = (2 * i + 1) * h
            a = rate + s * err
            assert a > Lip * h
            # Pair u-x and u+x. The odd part of (u±x)^2 drops out.
            for k in range(4):
                total += (
                    6
                    * comb(3, k)
                    * a ** (3 - k)
                    * (s * Lip) ** k
                    * (u * u * h ** (k + 1) / (k + 1) + h ** (k + 3) / (k + 3))
                )
        answers.append(total)
    return answers


def ratio(late, early):
    return [late[0] / early[1], late[1] / early[0]]


def run(n=SHELLS):
    # Reserve one tick for the measurement and a second for the worst
    # difference of the reported rate from the nominal rate in this design.
    early = bounds(sample(0, n), F(2, STEPS))
    return {s: ratio(bounds(sample(s, n), F(2, STEPS)), early) for s in (-1, 0, 1)}


def read():
    ids = d.read()
    pts = ids["cases"][0]["positions_milli"]
    assert pts[0] == (0, 0, 0)
    assert all(d.square(p, pts[0]) > 500**2 for p in pts[1:])
    assert d.square(d.order.HOME, pts[0]) > 500**2
    _, panel, _ = d.records()
    assert min(panel["productive_ticks"]) > 9000 + STEPS + 1
    intervals = run()
    assert intervals[-1][1] < 1 < intervals[1][0]
    return dict(
        manifest_sha256=ids["manifest_sha256"],
        panel_sha256=ids["panel_sha256"],
        receivers=ids["receivers"],
        extra_home=ids["extra_origin"],
        first_counts=[1000, 9000],
        central_interval=STEPS,
        supplied_optical_radius="1/2",
        marker_count=SHELLS,
        calibration="conditional flat optical survey, spherical clock rates",
        synthetic_controls=[
            dict(
                sign=s,
                volume_ratio=str(volume(s)),
                half_radius_ticks=str(STEPS * (1 + s * bump(F(1, 2)))),
                simulated_rates=list(map(str, sample(s, SHELLS))),
                volume_ratio_enclosure=list(map(str, intervals[s])),
            )
            for s in (-1, 0, 1)
        ],
        observed_interior_rates=None,
        observed_volume_ratio=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
