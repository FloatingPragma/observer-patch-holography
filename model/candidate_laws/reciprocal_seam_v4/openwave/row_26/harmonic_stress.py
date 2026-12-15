"""Recover two local scalar profiles from current signs, then compare their stress."""

from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np

from . import two_tails as t

OUT = Path(__file__).with_suffix(".json")
ETA = np.diag([-1, 1, 1, 1])
CENTRE = np.array([0.5, 0, 0, 0])
STEP = 1 / 32


def sky():
    rays = sorted(
        {
            tuple(s * x for s, x in zip(sign, v, strict=True))
            for v in permutations((0, 3, 4))
            for sign in product((-1, 1), repeat=3)
        }
    )
    directions = np.vstack([np.eye(3), -np.eye(3), np.array(rays) / 5])
    weights = np.repeat([19 / (144 * 6), 125 / (144 * 24)], [6, 24])
    return directions, weights


def frame(k):
    a, b = k[0], k[1:]
    beta = np.linalg.norm(b)
    z = b / beta
    x = np.cross(z, [0, 0, 1])
    x /= np.linalg.norm(x)
    y = np.cross(z, x)
    return np.array([np.r_[a, -b], np.r_[0, x], np.r_[0, y], np.r_[-beta, a * z]])


def pulse(k, n, h):
    nu, weight = sky()
    x, y = frame(k)[1:3, 1:]
    quad = (nu @ x) ** 2 - (nu @ y) ** 2
    linear = k[0] - 3 * (nu @ k[1:])
    lags = np.arange(-4, 5)
    taps = -np.sign(lags) * h[abs(lags)] * n / 2

    def read(point):
        z = point[0] - nu @ point[1:]
        if not np.allclose(z * n, np.rint(z * n), rtol=0, atol=1e-10):
            raise ValueError("off the sweep grid")
        s = z[:, None] + lags / n
        if np.any((s < 0.25) | (s > 0.75)):
            raise ValueError("outside the pulse plateau")
        even = s / 2 + 5 / 4 * quad[:, None] * s**3
        odd = linear[:, None] * s**2 / 4
        return np.array([weight @ ((even + sign * odd) @ taps) for sign in (1, -1)])

    return read


def derivatives(read):
    """Symmetric differences of the recovered quadratic displacements."""
    v = read(CENTRE)
    offsets = STEP * np.eye(4)
    first = np.array(
        [(read(CENTRE + e) - read(CENTRE - e)) / (2 * STEP) for e in offsets]
    )
    second = np.array(
        [
            [
                (
                    read(CENTRE + e + d)
                    - read(CENTRE + e - d)
                    - read(CENTRE - e + d)
                    + read(CENTRE - e - d)
                )
                / (4 * STEP**2)
                for e in offsets
            ]
            for d in offsets
        ]
    )
    return v, first, second


def sources(k, read):
    a = k @ CENTRE
    psi, d, dd = derivatives(read)
    phi = a * psi
    grad = a * d + np.outer(k, psi)
    hess = a * dd + k[:, None, None] * d[None, :, :] + k[None, :, None] * d[:, None, :]
    difference = np.array([1, -1])
    u = phi**2 @ difference
    du = 2 * grad @ (phi * difference)
    kinetic = (grad * difference) @ grad.T
    cov = (
        2 * (kinetic + hess @ (phi * difference))
        + (np.outer(k, du) + np.outer(du, k) - ETA * (k @ ETA @ du)) / a
    )
    metric = ETA / a**2
    box = a**2 * np.trace(ETA @ cov)
    canonical = kinetic - ETA * np.trace(ETA @ kinetic) / 2
    conformal = canonical + ((box - 3 * u) * metric - cov) / 6
    extra = (box + 3 * u) * metric - cov
    axes = a * frame(k)
    return psi, u, box, axes @ conformal @ axes.T, axes @ extra @ axes.T


def report():
    data = json.loads(t.OUT.read_bytes())
    k = np.array(data["panels"][0]["coefficients"]) / np.sqrt(
        data["reference_determinant"]
    )
    tape = t.guide.tapes(4)
    h = 2 * t.guide.ordered(tape).imag
    trials = {}
    for n in (160, 320):
        psi, u, box, conf, extra = sources(k, pulse(k, n, h))
        trials[str(n)] = dict(
            psi=psi.tolist(),
            U=u,
            box_U=box,
            conformal=conf.diagonal().tolist(),
            per_c0=extra.diagonal().tolist(),
            control_c0_one_twelfth=(conf + extra / 12).diagonal().tolist(),
        )
    return dict(
        scope="Prepared guide signs. Conditional stress contrast in the calibrated scalar limit.",
        group=data["group"],
        manifest_sha256=data["manifest_sha256"],
        calibration_sha256=sha256(t.OUT.read_bytes()).hexdigest(),
        field=data["fields"][0],
        gain_coefficients=k.tolist(),
        flat_frame=frame(k).tolist(),
        point=CENTRE.tolist(),
        sweeps_0_to_4_XY=tape.tolist(),
        h=h.tolist(),
        trials=trials,
        measured_pressure=None,
        measured_metric_response=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
