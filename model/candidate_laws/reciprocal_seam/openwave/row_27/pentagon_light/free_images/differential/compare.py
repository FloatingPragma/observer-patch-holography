"""Signed differential timing and the integrated excess of a surveyed cone."""

import argparse
from hashlib import sha256
import json
from math import asin, degrees, pi, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .. import reader

HERE = Path(__file__).resolve().parent
FAN = HERE.parent
C = 1 / sqrt(6)
AREA = sqrt(3) / 2
EPS = 5.2e-11
CUT = 1e-5
TRIAL = (168, 45, 840)


def acquire(magnetic=False):
    from ..measure import build, run

    with TemporaryDirectory() as temp:
        exe = build(temp, magnetic)
        raw = np.vstack([run(exe, m, *TRIAL) for m in (5, 6)])
    return np.rint(raw * reader.UNIT).astype(np.int64)


def timing(counts, eps):
    """One first lobe on each channel. Certify its index before interpolating."""
    times = []
    error = []
    marks = []
    for z in reader.smooth(counts).T:
        peaks = np.flatnonzero(
            (z[1:-1] > z[:-2]) & (z[1:-1] >= z[2:]) & (z[1:-1] > CUT)
        )
        if not peaks.size:
            return None
        i = int(peaks[0]) + 1
        assert 14 < i < len(z) - 15
        earlier = np.maximum(
            CUT - z[1:i], (np.maximum(z[: i - 1], z[2 : i + 1]) - z[1:i]) / 2
        )
        assert earlier.min() > eps
        a, b, c = z[i - 1 : i + 2]
        assert min(b - CUT, (b - max(a, c)) / 2) > eps
        mass = 2 * b - a - c
        offset = (c - a) / (2 * mass)
        times.append(i + 1 + offset)
        marks.append(i + 1)
        error.append(eps * (1 + 4 * abs(offset)) / (mass - 4 * eps))
    g = -C * ((np.array(times[1:]) - times[0]) @ reader.ANGLE) / 3
    bound = C * sum(error[1:]) / 3
    return dict(
        times=times,
        marks=marks,
        incident=[g.real, g.imag],
        bearing=float(np.angle(g, deg=True)),
        norm=abs(g),
        time_error=max(error),
        angle_error=degrees(asin(bound / abs(g))),
    )


def weight(u):
    return np.where(abs(u) <= 0.4, np.cos(pi * u / 0.8) ** 4, 0)


def prediction(theta, n=64):
    """Dimensionless signed aperture from the angular integral, no data inputs."""
    p = 6 / 5
    a = p * np.array([2 * theta, 2 * pi - 2 * theta])
    x, w = np.polynomial.legendre.leggauss(n)
    t = 0.2 * (1 + x)
    phi = (pi / 4) * (1 + x)
    b = np.sqrt((1 + C * t / 2) ** 2 - 1)[:, None] * np.sin(phi)[None, :]
    u = 2 * np.arcsinh(b)
    W = sum(-p * np.sin(q) / (2 * pi * (np.cosh(p * u) - np.cos(q))) for q in a)
    H = (W / np.sqrt(1 + b * b)) @ (w * pi / 4) / (2 * pi * C)
    return (weight(t) * w * 0.2) @ H


def integrated(counts, rho):
    """Double primitive on the receiver channel, then the fixed temporal window."""
    t = np.arange(2, len(counts) + 2)
    assert t[-1] > rho * (2 / C + 0.4)
    w = weight(t / rho - 2 / C)
    z = np.cumsum(np.cumsum(counts[:, 0])) / (reader.UNIT * 3 * AREA)
    bound = (w @ (t * (t - 1) / 2)) * 3 * EPS / (3 * AREA)
    return w @ z, bound


def case(r, b, raw):
    pulse, plus, minus = raw
    rho = sqrt(r * r - r * b + b * b)
    theta = np.arctan2(sqrt(3) * b, 2 * r - b)
    arml = timing(pulse - minus, 2 * EPS)
    armr = timing(pulse - plus, 2 * EPS)
    diff = timing(plus + minus - pulse, 3 * EPS)
    amplitude, bound = integrated(pulse - plus - minus, rho)
    expected = prediction(theta)
    reference = timing(plus, EPS)["times"][0] - timing(minus, EPS)["times"][0]

    # Separate sensitivity check. A supplied weak lapse on the same chords
    # would produce this first-order *differential* proper-delay coefficient.
    def weak(length):
        return (np.log((2 * rho + length) / (2 * rho - length)) - length / rho) / C

    grad = np.array(arml["incident"]) - np.array(armr["incident"])
    shifted = np.vstack((np.zeros_like(plus[:1]), plus[:-1]))
    nuisance = timing(plus - shifted, 2 * EPS)
    # The time between the later ordinary lobe and the excess is read
    # on a material hand, keeping the discrete events before interpolation.
    start = max(arml["marks"][0], armr["marks"][0])
    stop = diff["marks"][0]
    rng = np.random.default_rng(2717 + r * 100 + b)
    counts = reader.hands.hand_counts(start, stop, 1.0, rng.uniform(-3, 3), 17, rng)
    banks = counts["moved_and_quarter_turned"]
    readings, rad = reader.hands.read_hand(banks, 5 * 2 * 17)
    value = readings[-1] - readings[0]
    return dict(
        ring=r,
        offset=b,
        receiver=[r, 3 * r - b],
        predicted_gap=(2 * r - b - sqrt(3) * r) / C,
        predicted_apex=2 * rho / C,
        predicted_bearing=-degrees(theta),
        plus=arml,
        minus=armr,
        diffracted=diff,
        ordinary_peak_gap=reference,
        peak_gap_residual=arml["times"][0] - armr["times"][0] - reference,
        test_lapse_derivative=weak(2 * r - b) - weak(sqrt(3) * r),
        signed_gap=arml["times"][0] - armr["times"][0],
        split=abs(arml["bearing"] - armr["bearing"]),
        split_from_gap_gradient=degrees(2 * asin(np.linalg.norm(grad) / 2)),
        lag=diff["times"][0] - max(arml["times"][0], armr["times"][0]),
        hand=dict(
            start=start,
            stop=stop,
            banks=banks,
            interval=[value - 2 * rad, value + 2 * rad],
        ),
        score=amplitude,
        rounding_bound=bound,
        cone=expected,
        ratio=amplitude / expected,
        null=timing(plus + minus - (plus + minus), 3 * EPS),
        delayed_plus_control_bearing=nuisance["bearing"] if nuisance else None,
    )


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def run(held):
    source = json.loads((FAN / "readings.json").read_text())["calibration"]["earlier"][
        "source"
    ]
    assert (
        digest(HERE.parents[4] / "runs" / "manifest.json") == source["manifest_sha256"]
    )
    inputs = [FAN / x for x in ("ports.npz", "odd.npz", "readings.json", "fan.cpp")]
    rows = []
    for r, path in zip((144, 180), inputs[:2], strict=True):
        with np.load(path) as data:
            for b in sorted(data.files, key=int):
                rows.append(case(r, int(b), data[b]))
    return dict(
        calibration=source["release"],
        manifest_sha256=source["manifest_sha256"],
        inputs={p.name: digest(p) for p in inputs + [HERE / "DESIGN.md"]},
        held_sha256=sha256(held.astype("<i8").tobytes()).hexdigest(),
        development=rows,
        held=case(*TRIAL[:2], held),
    )


def check(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k in x:
            check(x[k], y[k])
    elif isinstance(x, list):
        for a, b in zip(x, y, strict=True):
            check(a, b)
    elif isinstance(x, float):
        np.testing.assert_allclose(x, y, atol=1e-10, rtol=1e-11)
    else:
        assert x == y


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--acquire", action="store_true")
    args = parser.parse_args()
    path = HERE / "held.npz"
    if args.acquire:
        ports = acquire()
        if args.verify:
            with np.load(path) as bank:
                np.testing.assert_array_equal(ports, bank["ports"])
        else:
            np.savez_compressed(path, ports=ports)
    else:
        with np.load(path) as bank:
            ports = bank["ports"]
    out = run(ports)
    save = HERE / "readings.json"
    if args.verify:
        check(out, json.loads(save.read_text()))
    else:
        save.write_text(json.dumps(out, allow_nan=False, indent=2) + "\n")
    for row in out["development"] + [out["held"]]:
        print(
            row["ring"],
            row["offset"],
            row["lag"],
            row["diffracted"]["bearing"],
            row["ratio"],
        )
