"""Signed c2 timings and bearings around the compact c5 disk preparation."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
DIR = np.array([[1, 0], [0, 1], [-1, 1], [-1, 0], [0, -1], [1, -1]])
UNIT = DIR @ np.array([[1, 0], [0.5, np.sqrt(3) / 2]])
SIDE = 24
STOP = 3 * SIDE + 1
PERIOD = 384
APERTURE = np.vstack([[0, 0], DIR])
PLACES = dict(exterior=96, crossing=-SIDE // 2)
X, Y = np.ogrid[-PERIOD // 2 : PERIOD // 2, -PERIOD // 2 : PERIOD // 2]


def points(x):
    return np.array([[x, 0], [x + SIDE, 0], [x, SIDE]])


def packet(x, y, s, m):
    u, v = X - x, Y - y
    return np.maximum(1 - (u * u + u * v + v * v) / s**2, 0) ** (m - 0.5)


def lap(v):
    return 6 * v - sum(np.roll(v, tuple(d), axis=(0, 1)) for d in DIR)


def record(stream, stations, delay=0):
    """Flux in units sqrt(18). The midpoint electric write is C times stream."""
    loc = PERIOD // 2 + stations[:, None, :] + APERTURE
    xy = tuple(np.moveaxis(loc, -1, 0))
    series = np.zeros((STOP + 1, len(stations), 7))
    prev = np.zeros_like(stream)
    cur = -lap(stream) / 3
    for t in range(1 + delay, STOP + 1):
        series[t] = cur[xy]
        prev, cur = cur, 2 * cur - prev - lap(cur) / 9
    return series


def detector(history):
    # A back-bearing points from the receiver toward the emitting face.
    n = np.arange(2 * SIDE, 3 * SIDE + 1)
    peak = history[n, 0]
    dt = (history[n + 1, 0] - history[n - 1, 0]) / 2
    gradient = history[n, 1:] @ UNIT / 3
    bearing = dt @ gradient
    assert np.linalg.norm(bearing) > 1e-6
    return dict(
        count=n @ peak**2 / (peak @ peak),
        power=peak @ peak,
        degrees=(np.degrees(np.arctan2(bearing[1], bearing[0])) + 90) % 360 - 90,
        strength=np.linalg.norm(bearing),
    )


def turn(a):
    return (a + 180) % 360 - 180


def triangle(sig):
    # Ordered by receiver. Each station measures two local rays.
    result = {}
    for i, p in enumerate("ABC"):
        for j, q in enumerate("ABC"):
            if j != i:
                result[p + q] = detector(sig[j, :, i])
    angles = [
        abs(turn(result[a + b]["degrees"] - result[a + c]["degrees"]))
        for a, b, c in ("ABC", "BCA", "CAB")
    ]
    return result, angles


def calibration(stations):
    # One real launch delay and two displaced emitters on opposite sides of AB.
    a, b = stations[:2]
    checks = []
    for sign in (-1, 0, 1):
        offset = sign * np.array([1, -2])
        y = record(packet(*(a + offset), 8, 4.5), b[None, :], int(sign == 0))[:, 0]
        checks.append(detector(y))
    return checks


def survey(offset):
    stations = points(offset)
    pilots = [packet(*p, 8, 4.5) for p in stations]
    blank = np.stack([record(p, stations) for p in pilots])
    base, angles = triangle(blank)
    rows = []
    for s in (9, 15):
        for m in (3, 4):
            source = packet(0, 0, s, m)
            energy = np.sum(source * lap(source)) / 6
            dark = record(source, stations)
            # Propagate the combined initial fields independently, including
            # when both pulses are present at the same receiver.
            signed = []
            for sign in (-1, 1):
                signed.append(
                    np.stack(
                        [
                            (
                                record(sign * source + p, stations)
                                - record(sign * source - p, stations)
                            )
                            / 2
                            for p in pilots
                        ]
                    )
                )
            observations = [triangle(y) for y in signed]
            signal = blank[:, 2 * SIDE : -1, :, 0]
            product = signal * dark[None, 2 * SIDE : -1, :, 0]
            passed = ~np.eye(3, dtype=bool)
            rows.append(
                dict(
                    s=s,
                    m=m,
                    work=energy,
                    overlap=np.max(abs(product.transpose(0, 2, 1)[passed])),
                    dark_peak=np.max(abs(dark[2 * SIDE : -1, :, 0])),
                    max_trace_error=max(np.max(abs(y - blank)) for y in signed),
                    max_count_change=max(
                        abs(r[k]["count"] - base[k]["count"])
                        for r, _ in observations
                        for k in r
                    ),
                    max_angle_change=max(abs(sum(z) - 180) for _, z in observations),
                    max_bearing_change=max(
                        abs(turn(r[k]["degrees"] - base[k]["degrees"]))
                        for r, _ in observations
                        for k in r
                    ),
                )
            )
    return dict(stations=stations.tolist(), blank=base, angles=angles, arms=rows)


def exterior_control(mu):
    """Independent ray integrals in a supplied optical metric, in radians."""
    a, d, b = 8.0, 9.98, 10.0

    def u(r):
        return r / math.sqrt(1 - 2 * mu / r)

    p = u(d)

    # BC turns at d. With r=d+t^2, factor the zero before integrating.
    def wing(t):
        r = d + t * t
        return 2 * p / math.sqrt(r * (r * r + r * d + d * d - p * p))

    phi = quad(wing, 0, math.sqrt(b - d))[0]

    def miss(q):
        def integrand(r):
            return q / (r**2 * math.sqrt(1 - (q / u(r)) ** 2))

        return quad(integrand, a, b)[0] - phi

    q = brentq(miss, 0, u(a) * 0.95)
    alpha = 2 * math.asin(q / u(a))
    beta = math.asin(p / u(b)) - math.asin(q / u(b))
    return dict(
        mu=mu, phi=phi, angles=[alpha, beta, beta], deficit=math.pi - alpha - 2 * beta
    )


def run():
    assert PERIOD > 96 + SIDE + 1 + STOP + 18
    return dict(
        side=SIDE,
        stop=STOP,
        period=PERIOD,
        trials={name: survey(x) for name, x in PLACES.items()},
        calibration=calibration(points(PLACES["crossing"])),
        optical_controls=[exterior_control(mu) for mu in (0, 0.1, 1)],
    )


def verify(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k in x:
            verify(x[k], y[k])
    elif isinstance(x, list):
        for a, b in zip(x, y, strict=True):
            verify(a, b)
    else:
        assert math.isclose(x, y, rel_tol=5e-12, abs_tol=5e-11), (x, y)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    args = argparse.ArgumentParser()
    args.add_argument("--verify", action="store_true")
    data = run()
    if args.parse_args().verify:
        verify(data, json.loads((HERE / "readings.json").read_text()))
        print("Verified all six transmissions, source signs, overlap and ray controls.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
