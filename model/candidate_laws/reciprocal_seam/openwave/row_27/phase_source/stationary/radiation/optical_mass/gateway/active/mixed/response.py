"""Two independent draws from one fixed family of charged gate programmes."""

import argparse
import json
from pathlib import Path

import numpy as np

from .. import response as a

HERE = Path(__file__).resolve().parent
V, H, K = a.passive.V, a.H, a.K
S, C = np.sin(H), np.cos(H)
W = 4 * np.arange(1, 5)
CHOICES = a.CHOICES
# A signed integer is a lap count and the sign of the common half exchange.
# Repetitions are equal-probability tickets. Sender and receiver draw independently.
PROGRAMS = {
    **{f"single_{n:+d}": (n,) for n in [1, -1, 2, -2, 3, -3, 4, -4]},
    **{f"pair_{n}": (1, -n) for n in range(1, 5)},
    "same_work": (-1,) * 9 + (3,) + (-3,) * 8,
}


def exits(angle, lap, colour):
    b = (np.pi / 2 if lap > 0 else 3 * np.pi / 2) + colour * H
    # Feed the actual total turn to the existing two-exit implementation.
    return a.gate.exits(angle, 1, b - np.pi / 2)


def scalar_gate(lap, variance, signal=0.0, nodes=64):
    """Evaluate both exits without the trigonometric reduction."""
    w = 4 * abs(lap)
    x, p = a.gate.quadrature(nodes)
    z = w * (signal / K + x * np.sqrt(-2 * np.log(V) + variance / K**2))
    red, dr = exits(z, lap, -1)
    blue, db = exits(z, lap, 1)

    def pair(x, y):
        return np.sum(x.conj() * y, axis=-1) @ p

    j = 1j * w * pair(blue, db)
    np.testing.assert_allclose(j, 1j * w * pair(red, dr), rtol=0.0, atol=2e-14)
    return pair(red, blue), j.real


def direct(tickets, g, variance):
    """Separate, finite second hit from the sender channel's three displaced terms."""
    d = np.zeros(2)
    for i in tickets:
        shift = 4 * abs(i) * g
        for j in tickets:

            def read(z):
                m = scalar_gate(j, variance, z)[0]
                pilot = (
                    scalar_gate(j, variance, z - 6 * H)[1]
                    - scalar_gate(j, variance, z + 6 * H)[1]
                ) / 2
                return np.array([m.imag / (2 * CHOICES**2), -6 * H * pilot / CHOICES])

            d += (
                np.sign(i)
                * S
                * (read(0) - 0.5 * (read(shift) + read(-shift)))
                / len(tickets) ** 2
            )
    return d


def probabilities(tickets):
    t = np.array(tickets)
    match = abs(t[:, None]) == np.arange(1, 5)
    return match.mean(axis=0), np.sign(t) @ match / len(t)


def calibration(tickets):
    p, d = probabilities(tickets)
    m2 = d @ (W**2)
    m4 = d @ (W**4 * V ** (W**2))
    hand = p @ (W**2 * V ** (W**2))
    return dict(
        laps=p.tolist(),
        signed_laps=d.tolist(),
        signed_second=m2,
        active_work=-6 * H * S * m2 / (2 * K * CHOICES),
        standing_clock=hand * S * C / (2 * K**2 * CHOICES * H),
        standing_light=m4 * C / (8 * H * K**3),
    )


def change(g, v, tickets):
    """Red at A minus blue, for addressed encounters only."""
    p, d = probabilities(tickets)
    tm = np.zeros_like(g, dtype=float)
    pilot = np.zeros_like(g, dtype=float)
    finite = np.zeros_like(g, dtype=float)
    for j in np.flatnonzero(p):
        w = W[j]
        k = sum(
            d[i] * 2 * np.sin(g * W[i] * w / (2 * K)) ** 2 for i in np.flatnonzero(d)
        )
        x = S * V ** (w**2) * np.exp(-(w**2) * v / (2 * K**2)) * k
        tm += p[j] * S * x
        pilot += d[j] * w**2 * C * x / (2 * K)
        finite += d[j] * w * C * np.sin(-6 * H * w / K) * x / 2
    return tm, pilot, finite


def centre_weights(sites, psi):
    """Adjoint of the full marker step for an imaginary clock difference."""
    phase, kernel, xy = a.gate.band(a.passive.t.f.PERIOD, H)
    origin = tuple(sites.T)
    launch = np.zeros_like(phase)
    launch[origin] = psi
    x = xy[:, :, 0]
    out = np.fft.ifft2(np.fft.fft2(launch) * phase)
    forward = np.fft.ifft2(np.fft.fft2(x * out) * phase.conj())[origin]
    diagonal = np.fft.ifft2(np.fft.fft2(x) * np.fft.fft2(kernel).conj())[origin].real
    return 2 * psi * ((forward.conj() * (S - 1j * C)).real - S * psi * diagonal)


def records(g, v, tickets, sites, weights):
    heart = np.flatnonzero((sites == 0).all(axis=1)).item()
    # Axes are lag, range, possible packet address.
    tm = change(g, v, tickets)[0]
    release = (tm @ weights) / (CHOICES**2 * len(sites))
    y, j, b = change(g[:, :, heart], v[:, heart], tickets)
    clock = -C * y / (H * CHOICES**2)
    optical = -j / (2 * H * CHOICES)
    unit = -6 * H * b / CHOICES
    assert np.max(abs(release[0])) == 0.0
    out = []
    for i, r in enumerate(a.RADII):
        assert np.all(clock[:r, i] == 0.0) and np.all(optical[:r, i] == 0.0)
        lag = 4 * r
        d = dict(radius=int(r))
        for key, x in (
            ("dx", release),
            ("clock", clock),
            ("optical", optical),
            ("count_two", unit),
        ):
            z = x[1:, i]
            d[key] = [z.mean(), x[lag, i], x[-1, i]]
        # Count resolved inward/outward records, retaining all other lags in mean.
        d["signed_lags"] = [
            int((release[:, i] < -1e-18).sum()),
            int((release[:, i] > 1e-18).sum()),
        ]
        out.append(d)
    return out


def replay():
    sites, psi = a.gate.packet()
    coords = sites[None, :, :] + np.column_stack((a.RADII, 0 * a.RADII))[:, None, :]
    assert a.LAGS + 1 + abs(coords).max() < a.passive.t.c.CROP
    g = a.green(coords)
    weights = centre_weights(sites, psi)
    v = a.passive.vs(coords).reshape(coords.shape[:2])
    cases = {}
    for name, tickets in PROGRAMS.items():
        cases[name] = dict(
            calibration=calibration(tickets),
            blank=records(g, 0 * v, tickets, sites, weights),
            standing=records(g, v, tickets, sites, weights),
        )
    return dict(
        counts=a.LAGS,
        sites=len(sites),
        choices=CHOICES,
        maximum_single_lap_angle=float((abs(g) * 16 / K).max()),
        maximum_angle=float((abs(g) * 256 / K).max()),
        ordered_columns=["uniform_mean", "lag_4R", "lag_352"],
        cases=cases,
    )


def verify(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for key in x:
            verify(x[key], y[key])
    elif isinstance(x, list):
        for a1, b1 in zip(x, y, strict=True):
            verify(a1, b1)
    elif isinstance(x, (int, str)):
        assert x == y
    else:
        np.testing.assert_allclose(x, y, rtol=1e-8, atol=1e-20)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = replay()
    if args.verify:
        verify(data, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified gate mixtures, active work, local clocks, signed pilots and packet readouts."
        )
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
