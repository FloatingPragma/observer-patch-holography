"""A shared pulse controls the sign of a separate, unmodified colour pilot."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import signed_marks as marks

SPAN = 1 / 8
WIDTH = 1 / 80
OUT = Path(__file__).with_suffix(".json")


def record(n, side, copies=1):
    """C at centre, B at displacement SPAN. Reversals occur only on the ordered control."""
    length = round(2 * SPAN * n)
    start = 3 * n // 8 + side * round(n * WIDTH / 2)
    source = marks.ORIGIN + start / n
    rings = np.arange(length + 1)
    count = copies * 2 * length
    weights = np.full(length + 1, 1 / length)
    weights[[0, -1]] /= 2
    k, g = marks.shape(WIDTH, n)
    stops = np.arange(start, start + length + 3)
    tape = marks.blank()
    empty, means = marks.launch(k, g / sqrt(count), stops, tape)
    # Each sign mean is for the positive hidden sign; the negative sign reverses both.
    early = means[0]
    result = []
    for slip in range(3):
        b = source + SPAN + slip / n
        late = float(weights @ means[rings + slip])
        pilot = float(weights @ tape[rings + slip].imag)
        raw = early * late * pilot
        gain = 2 * n**2 * source * b * count / pi
        result.append(
            dict(
                slip=slip,
                b=b,
                pilot=pilot,
                bit_product=early * late,
                product_contrast=raw,
                locked_contrast=early
                * float(weights @ (means[rings + slip] * tape[rings + slip].imag)),
                coefficient=gain * early * late / empty**2,
                field_response=4 * n * n * source * b * pilot,
            )
        )
    # Separate ordered comparison at b-a=SPAN/2. Some projected delays are negative.
    lag = rings - length // 4
    assert 2 * length == count // copies
    _, interior = marks.launch(k, g / sqrt(count), start + lag, tape)
    comm = np.sign(lag) * tape[abs(lag)].imag
    b = source + SPAN / 2
    scale = 4 * n * n * source * b * 2 * n * n * source * b * count / (pi * empty**2)
    ordered = dict(
        b=b,
        independent=scale * early * (weights @ interior) * (weights @ comm),
        locked=scale * early * (weights @ (interior * comm)),
    )
    return dict(
        ordered=ordered,
        n=n,
        channels=count,
        early_stop=start,
        a=source,
        empty=empty,
        relative=side,
        rates=result,
    )


def report():
    return dict(
        scope="One sign at each endpoint from distinct channels. Independent blank pilot. Unit source load.",
        launches=[record(n, side) for n in (960, 2560) for side in (-1, 0, 1)],
        repeated=record(960, 1, 8),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
