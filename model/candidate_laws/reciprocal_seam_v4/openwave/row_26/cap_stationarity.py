"""A fixed-area survey for the fixed-volume test, conditional on a static round vacuum."""

import json
from math import asin, atanh, log, sqrt
from pathlib import Path

import numpy as np

from . import guide_entropy as q

OUT = Path(__file__).with_suffix(".json")


def vacuum(x):
    """Dimensionless proper volume, area, lapse and one-way optical duration."""
    n = sqrt(1 - x * x)
    return (asin(x) - x * n) / 2, x * x, n, atanh(x)


def echo(x):
    """One-way changes from the y^2 and y^4 radial controls at fixed area."""
    a = atanh(x) - x
    return np.array([a, a - x**3 / 3])


def volumes(x):
    """Integrate y^4/q and y^6/q on the background."""
    v, _, n, _ = vacuum(x)
    j4 = (3 * v - x**3 * n) / 4
    j6 = (5 * j4 - x**5 * n) / 6
    return np.array([j4, j6])


def null_echo(x):
    e = echo(x)
    return np.array([-e[1] / e[0], 1.0])


def invert(x, y):
    """Predict the fixed-area volume change from the two ONE-WAY durations in this family."""
    return np.linalg.solve(np.stack([echo(x), echo(y)], axis=1), volumes(x))


def forecast(x):
    v, b, n, u = vacuum(x)
    e = echo(x)
    d = volumes(x)
    h = null_echo(x)
    y = x / sqrt(2)
    gain = invert(x, y)

    def rnd(z):
        return round(float(z), 13)

    return dict(
        share=rnd(b),
        volume=rnd(v),
        area_per_volume=rnd(2 * n / x),
        one_way=rnd(u),
        volume_controls=list(map(rnd, d)),
        echo_controls=list(map(rnd, e)),
        hidden=list(map(rnd, h)),
        hidden_volume=rnd(d @ h),
        hidden_fixed_volume_area=rnd(-2 * n / x * (d @ h)),
        hidden_outer_return=rnd(2 * (e @ h)),
        hidden_inner_return=rnd(2 * (echo(y) @ h)),
        second_share=rnd(y * y),
        gain_from_returns=list(map(rnd, gain / 2)),
        absolute_gain=rnd(np.linalg.norm(gain / 2, 1)),
    )


def report():
    # No radial comparator is present in the seven-holder registration.
    measured = np.stack([q.slopes(t, 0.5)[q.groups().index("BCD")] for t in (5, 6)])
    np.testing.assert_allclose(
        measured, log(5 / 3) / 7 * np.array([[1, 0], [1, 1]]), atol=1e-14
    )
    return dict(
        manifest_sha256=q.g.a.DATA["manifest_sha256"],
        source=dict(
            stops=[5, 6],
            tangents=["X/7", "Y/7"],
            scale=q.SCALE,
            entropy_nats=q.pack(measured),
        ),
        measured_area=None,
        measured_volume=None,
        measured_echo=None,
        controls=[forecast(sqrt(b)) for b in (0.2, 0.35, 0.5, 2 / 3)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
