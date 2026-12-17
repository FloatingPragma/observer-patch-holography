"""Only the real and imaginary sign means are handed to the dimension reader.

Use two pairs of disjoint six-neighbour stars on a regular periodic patch.
Their variance is calibrated at either receiver before comparing the two arms.
"""

import json

import numpy as np

SIDE = 96
DIGITS = 10**10
# First and second centre, clock offset, triangle width, bin width, analyser phase.
PAIRS = {
    "L": ((0, 0), (3, 0), 7, 176, 29, 1),
    "R": ((48, 48), (50, 50), 13, 272, 34, 1j),
}


def native(side=SIDE):
    x = 2 * np.pi * np.arange(side) / side
    k, l = x[:, None], x[None, :]
    m = 4 * (np.sin(k / 2) ** 2 + np.sin(l / 2) ** 2 + np.sin((k - l) / 2) ** 2)
    m[0, 0] = 1
    theta = 2 * np.arcsin(np.sqrt(m) / 6)
    measure = 1 / np.sqrt(m * (1 - m / 36))
    measure[0, 0] = 0
    return k, l, theta, measure


def digits(z):
    return (
        np.stack([np.rint(z.real * DIGITS), np.rint(z.imag * DIGITS)], axis=-1)
        .astype(int)
        .tolist()
    )


def panel(name, side=SIDE):
    start, end, origin, width, b, phase = PAIRS[name]
    k, l, theta, measure = native(side)
    # The weights of the star sum are a compact inverse second difference.
    ii = np.arange(1 - width, width)
    pulse = -(width - abs(ii)) / width**2
    pulse[width - 1] += 1
    u = np.r_[0.0, -np.cumsum(np.cumsum(pulse))[:-1]]
    assert abs(u[0]) + abs(u[-1]) < 1.0e-10
    assert np.max(abs(2 * u - np.roll(u, 1) - np.roll(u, -1) - pulse)) < 1e-11
    # Positive symbol of the sum divided by nine. The opposite convention
    # at both ends gives exactly the same readings.
    angle = 2 - 2 * np.cos(theta)
    filt = np.zeros_like(theta)
    for i, z in enumerate(u[width - 1 :]):
        filt += (1 if i == 0 else 2) * z * np.cos(i * theta)
    weight = measure * (angle * filt) ** 2
    weight /= weight.sum()
    spatial = np.cos((end[0] - start[0]) * k + (end[1] - start[1]) * l)
    forward = np.exp(-1j * theta)
    prop = weight.astype(complex)
    moments = []
    for _ in range(3 * (b - 1) + 1):
        moments.append([prop.sum(), (spatial * prop).sum()])
        prop *= forward
    c = np.array(moments)
    # Positive and negative displacement on one arm. Both paths are
    # defined in chronological order even when their supports overlap.
    return {
        "marks": (origin + np.arange(len(c))).tolist(),
        "box_writes": b,
        "same_and_remote": digits(phase * np.exp(-1 + c)),
        "opposite_polarity": digits(phase * np.exp(-1 - c)),
    }


def make():
    return {
        "domain": "Simulated signed phase means on the enrolled periodic regular field, with vacuum and phase controls",
        "digits": DIGITS,
        "panels": {k: panel(k) for k in PAIRS},
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
