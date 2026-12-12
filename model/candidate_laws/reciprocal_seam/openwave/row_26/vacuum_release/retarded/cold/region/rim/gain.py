"""Operational extensions of the magnetic reading interval, on matched copies."""

import argparse
from functools import cache
import json
from math import factorial, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre, spherical_jn

HERE = Path(__file__).parent
ALPHA = sqrt(3) / (8 * pi)
N = 7


@cache
def nodes(n):
    return roots_legendre(n)


def pulse_energy(n=320, cutoff=64):
    """Ordinary time spectrum. f(t)=(1-t²)^N on [-1,1], zero otherwise."""
    x, w = nodes(n)
    omega = (1 + x) * cutoff / 2
    scale = (2 ** (N + 1) * factorial(N) / omega**N) ** 2
    j = np.array([spherical_jn(i, omega) for i in (N, N + 1)])
    # The second entry uses the negative derivative of the transform.
    return j**2 @ (w * ALPHA * omega**3 * scale * cutoff / 2)


def cost(radius, centre, offset, n=320, cutoff=64):
    """Nested-interval relative entropy from the modular line spectrum."""
    x, w = nodes(n)
    y = x + offset - centre
    assert radius > abs(offset - centre) + 1
    s = np.log((radius + y) / (radius - y))
    clock = (radius**2 - y**2) / (2 * radius)
    peak = (radius**2 - (offset - centre) ** 2) / (2 * radius)
    nu = (x + 1) * peak * cutoff / 2
    # Transform on the pulse support, keeping the Jacobian and the field weight.
    weight = w * (1 - x * x) ** N / clock**1.5
    g = np.exp(1j * nu[:, None] * s) @ weight
    spectral = ALPHA * (nu**2 + 0.25) * np.tanh(pi * nu)
    return pi * peak * cutoff * (w @ (nu * spectral * abs(g) ** 2))


def records(R, u, offset=0, n=320, cutoff=64):
    base = cost(R, 0, offset, n, cutoff)
    left, right = [
        cost((1 + u) * R, sign * u * R, offset, n, cutoff) - base for sign in (-1, 1)
    ]
    gain = left + right
    # Clock scales measured at t=0 on all three blanks.
    base_rate = R / 2
    added_rate = ((1 + u) ** 2 - u**2) * R / (2 * (1 + u)) - base_rate
    normal = base_rate / (2 * added_rate)
    calibrated = normal * gain
    return dict(
        radius=R,
        ratio=u,
        offset=offset,
        central=base,
        left=left,
        right=right,
        gain=gain,
        balance=base - gain,
        calibrated=calibrated,
        read_energy=(base + calibrated) / (2 * pi * R),
        read_moment=R * (calibrated - base) / (2 * pi),
        read_first=normal * (right - left) / (2 * pi),
    )


def pair(first, last):
    a, b = first["radius"], last["radius"]
    return {
        key: (b * last[key] - a * first[key]) / (b * b - a * a)
        for key in ("central", "gain", "balance", "calibrated")
    }


def survey():
    e, i = pulse_energy()
    data = []
    for scale in [0.5, 1, 2]:
        shots = [records(R, scale) for R in (2, 4, 6)]
        data.append(
            dict(
                extensions=shots, paired=[pair(x, y) for x, y in zip(shots, shots[1:])]
            )
        )
    return dict(
        power=N, energy=e, second_moment=i, readings=data, shifted=records(4, 1, 0.375)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    receipt = HERE / "readings.json"
    result = survey()
    if parser.parse_args().verify:
        from ...ruler import check

        check(result, json.loads(receipt.read_text()))
    else:
        receipt.write_text(json.dumps(result, indent=2) + "\n")
