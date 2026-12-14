"""Two adjacent mass averages and a held clock, range and angle comparison."""

from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import word_bearing as w
from ..row_26 import word_angles as axes

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
EPS = 0.000010001
SLOTS = [(0, None), (0, None), (1, 0), (2, None), (1, 2), (2, None), (3, 2), (3, None)]
WORDS = np.arange(243).reshape((3,) * 5)
SWAPS = [WORDS.swapaxes(j, j + 1).ravel() for j in range(4)]
K = sqrt(15) - 2 * sqrt(3)


def pack(x):
    return np.rint(UNIT * np.asarray(x)).astype(np.int64).tolist()


def ten_odds(v):
    """Ten times the terminal sign probabilities for the integer X or Y launch."""
    assert v @ v == 10
    for i, j in [(0, 2), (1, 3)]:
        assert np.array_equal(v[SWAPS[i]], -v[SWAPS[j]])
    # For an isolated turn the real and imaginary pieces are orthogonal
    # in the squared norm after applying the real antisymmetrizer.
    num = []
    for k, turn in SLOTS:

        def diff(x):
            d = x - x[SWAPS[k]]
            return d @ d

        n = diff(v) + (diff(v) if turn is None else diff(v[SWAPS[turn]]))
        assert n % 8 == 0
        num.append(n // 8)
    return np.asarray(num)


def high_odds():
    """The mean of ten odd projectors is central in the permutation algebra."""
    n = np.arange(243)
    tr = 0
    for i in range(4):
        for j in range(i + 1, 5):
            swap = WORDS.swapaxes(i, j).ravel()
            tr += (
                243
                - np.sum(n == swap)
                - np.sum(n == SWAPS[0])
                + np.sum(swap == SWAPS[0])
            )
    assert tr == 4 * 10 * 81 * 2 // 5
    return np.full(8, 4)


def guides(d):
    """All coordinates are differences in tenths, in the physical holder order."""
    a, b, c, e, f, g, h, j = d
    assert b == a and g == e and a % 2 == 0
    active = np.array([a, b, e, g, 0])
    left = np.array([a // 2, c, f, h, j])
    right = left[[0, 2, 1, 4, 3]]
    assert np.array_equal(left, right)  # zero longitudinal flux
    return active + left + right, left + right - active


def predictions():
    first = (w.REST[1] - w.REST[0]) * 2 / 3
    second = (w.REST[2] - w.REST[1]) * 2 / 5
    delta = 2 * EPS * abs(second - first).sum()
    width = 2 * EPS * abs(second).sum()
    lo, hi = 9.6 - width, 9.6 + width
    n = [lo / 2 - 1.5 * delta, hi / 2]
    b = [K * lo - sqrt(3) * delta, K * hi]
    return dict(
        error_per_rate=EPS,
        clock=pack(n),
        bend=pack(b),
        ratio=pack([b[0] / n[1], b[1] / n[0]]),
    )


def read():
    src = w.t.OUT.read_bytes()
    data = json.loads(src)
    assert data["chart"] == w.t.c.m.t.src.shared_relays.preparation(4)
    _, x, y = w.t.c.score_clock.launches()
    high = high_odds()
    trials = {}
    _, high_state, _, _ = w.t.j.prepare()
    ops = axes.effects()
    for key, v in (("X", x), ("Y", y)):
        odd = ten_odds(v)
        physical = []
        for rotated in (odd, ten_odds(v[WORDS.T.ravel()])):
            energy, pressure = guides(rotated - high)
            physical.append(
                [energy, pressure] if not physical else [energy[::-1], pressure[::-1]]
            )
        for tag, q in ((key, odd), ("odd_pair", high)):
            rates = np.asarray(data["trials"][tag]["odd"]) / data["scale"]
            assert abs(q / 10 - rates).max() < 1e-10
        # Independent receiver instrument. Differentiate the inverse
        # determinant at the common I/4 reference, with no fitted angle.
        pairs = axes.samples(np.outer(v, v) / 10 - high_state)
        angles = np.array(
            [
                -4 * np.trace(axes.transfer(z, ops), axis1=1, axis2=2).mean()
                for z in pairs
            ]
        )
        o, i = (odd[[0, 3]] - 4) / 10
        assert abs(angles - [-3 * o, -1.5 * i, -1.5 * i]).max() < 1e-13
        moments = w.REST @ (odd - high) / 10
        means = 2 * np.diff(moments) / [3, 5]
        trials[key] = dict(
            odd=pack(odd / 10),
            energy_and_pressure_AB=pack(np.array(physical) / 10),
            rest=pack(moments),
            angle_slopes=pack(angles),
            joint_entropy_slope=pack(log(2) * (o + i) / 4),
            shell_means=pack(means),
        )
    return dict(
        chart=data["chart"],
        input_sha256=sha256(src).hexdigest(),
        unit=UNIT,
        subtract="odd_pair",
        contrasts=trials,
        conditional_Y=dict(
            log_spacing=pack(4.8),
            bend=pack(9.6 * K),
            radial_echo=pack(9.6 * (2 * log(2) - 1)),
            bend_to_spacing=pack(2 * K),
            interval=predictions(),
        ),
        proper_clocks=None,
        measured_bend=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
