"""Infer the angular loss when two closures share one corner."""

import argparse
from hashlib import sha256
import json
from math import asin, sqrt

import numpy as np

from .angular import (
    ANGLES,
    AXES,
    DIRECTIONS,
    H,
    HERE,
    SHIFTS,
    SIDES,
    Patch,
    collider,
    matches,
    read,
)


def arrivals(side, stepper):
    """Record ninths. A joined face now carries three ordinary weights."""
    patch = Patch(side, 2)
    n = patch.count
    e = patch.C[:, :n].toarray()
    b = np.zeros((9 * n, n))
    stepper(patch).step(e, b)
    assert np.max(abs(9 * b - np.rint(9 * b))) < 1e-12
    r, c = np.nonzero(b)
    return dict(
        ports=n,
        ninths=np.column_stack((r, c, np.rint(9 * b[r, c]))).astype(int).tolist(),
    )


def decode(signals, side):
    # Ninths need their own input scale. Read the raw nonsymmetric spectrum.
    n = signals["ports"]
    i, j, value = np.array(signals["ninths"]).T
    shifts = (SHIFTS @ AXES)[i // n]

    def speed(direction, angle):
        action = np.zeros((n, n), complex)
        phase = np.exp(1j * angle * (shifts @ direction))
        np.add.at(action, (i % n, j), -H * value * phase / 9)
        roots = np.linalg.eigvals(action)
        assert abs(roots.imag).max() < 1e-11 and min(roots.real) > 0
        return (2 * asin(sqrt(min(roots.real)) / 2) * side / angle) ** 2

    a, b = ANGLES
    x, y, plus, minus = [
        (a * a * speed(p, b) - b * b * speed(p, a)) / (a * a - b * b)
        for p in DIRECTIONS
    ]
    shear = plus - (x + y) / 2
    assert abs(minus - (x + y) / 2 + shear) < 5e-9
    return np.array([[x, shear], [shear, y]])


def survey():
    raw = (HERE / "angular.json").read_bytes()
    earlier = json.loads(raw)
    _, stepper, digests = collider()
    assert earlier["collider"] == digests and earlier["phase_steps"] == list(ANGLES)
    panels = []
    for side, control in zip(SIDES, earlier["panels"], strict=True):
        reference = control["rows"][0]
        assert control["side"] == side and reference["join"] is None
        N = side**2
        D0 = read(reference["signals"], side)
        signals = arrivals(side, stepper)
        D = decode(signals, side)
        loss = N * (1 - sqrt(np.linalg.det(D0) / np.linalg.det(D)))
        expected = np.eye(2) * ((N + 1) / (6 * (N - 1)))
        np.testing.assert_allclose(D, expected, atol=4e-9, rtol=0)
        assert abs(loss - 2 * N / (N + 1)) < 1e-4
        panels.append(
            dict(
                side=side,
                signals=signals,
                speed_squared=D.round(7).tolist(),
                loss=round(loss, 5),
            )
        )
    return dict(
        collider=digests,
        reference_sha256=sha256(raw).hexdigest(),
        phase_steps=ANGLES,
        panels=panels,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    data = json.loads(json.dumps(survey()))
    if parser.parse_args().verify:
        assert matches(HERE / "double.json", data)
        print("Verified the triple-face pulse gains, two speeds, shear and loss.")
    else:
        print(json.dumps(data, separators=(",", ":")))
