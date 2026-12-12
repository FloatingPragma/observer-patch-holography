"""A freely spreading disk and a separate signed light packet crossing a row of loops."""

import argparse
import json
from pathlib import Path

import numpy as np

from ..held import lens

HERE = Path(__file__).resolve().parent
H, K, C = lens.H, lens.KAPPA, lens.C
AREA = np.sqrt(3) / 2
PERIOD = 1024
END = 172
ROW = np.arange(20, 257)
RANGES = (96, 128)
BETA = 5 / 4
W = 2
FLUENCE = K * AREA / (2 * np.pi * C * H)
GAIN = 1 / (2 * np.sqrt(2) * H**2)


def visibility():
    a = np.pi * np.arange(PERIOD) / PERIOD
    i, j = a[:, None], a[None, :]
    lam = 4 * (np.sin(i) ** 2 + np.sin(j) ** 2 + np.sin(i - j) ** 2)
    return np.exp(-np.sqrt(lam / (1 - lam / 36)).mean() / 72)


V = visibility()


def packet(s, radius=RANGES[-1]):
    # h*H applied once to the exact electric disk stream, in raw c4 units.
    span = 2 * s
    i, j = np.ogrid[-span : span + 1, -span : span + 1]
    f = np.sqrt(K) * np.maximum(0, 1 - (i * i + i * j + j * j) / s**2) ** 3.5
    lap = 6 * f - sum(np.roll(f, tuple(d), axis=(0, 1)) for d in lens.hold.U)
    energy = H * np.sum(f * lap) / (2 * K)
    t = 4 * radius + END
    assert t + span + abs(ROW).max() < PERIOD
    b = lens.history(-H * lap, t, np.stack([ROW, 0 * ROW], axis=-1))
    return energy, b


def kernel(r):
    a = np.array([[r - 1, 2], [int(r * BETA) - 1, 2], [r - 2, 2], [r, 2]])
    sites = np.stack([ROW, 0 * ROW], axis=-1)
    pulse = np.zeros((3, 3))
    pulse[1, 1] = -6 * H
    pulse[tuple((1 + lens.hold.U).T)] = H
    return lens.history(pulse, END, a[:, None] - sites)


def contrast(b, r, w=W):
    # Sum over source ages 0..4r. Use sin² to preserve small differences.
    exposure = 2 * np.sin(w * b / (2 * K)) ** 2
    total = np.vstack([np.zeros(len(ROW)), exposure.cumsum(axis=0)])
    return total[4 * r + 1 : 4 * r + END + 2] - total[: END + 1]


def propagate(kernel, current):
    n = 2 * len(current)
    t = np.fft.rfft(current, n, axis=0)
    g = np.fft.rfft(kernel, n, axis=0)
    return np.fft.irfft(np.einsum("tx,tix->ti", t, g), n, axis=0)[: END + 1]


def readings(r, wave, delta):
    n = np.arange(len(wave))
    time = (n @ wave**2) / (wave @ wave)
    delay = 2 * ((n - time) * wave) @ delta / (wave @ wave)
    d = np.gradient(wave)
    shift = -d @ delta / (d @ d)
    theta = C * (shift[1] - shift[0]) / ((BETA - 1) * r)
    local = C * (shift[3] - shift[2]) / 2
    return dict(
        free=time,
        delay=delay[:2].tolist(),
        shift=shift[:2].tolist(),
        theta=theta,
        local=local,
    )


SLOTS = (END + 1) * len(ROW)


def incoming(w=W, weak=False):
    incident, direct = lens.signal(END)[:, [0, 2]].T
    a = w * incident / K
    return direct, w * V ** (w * w) / 2 * (a if weak else np.sin(a))


def replay(r, b, energy, g, width, w=W, weak=False):
    direct, j = incoming(w, weak)
    # Sum over ages, derivative in per-site per-count activation probability.
    scale = GAIN * w**4 * V ** (w * w) / (4 * K**3) * FLUENCE * energy
    current = -j[:, None] * contrast(b, r, w)
    wave = lens.smooth(direct, width)
    delta = lens.smooth(propagate(g, current), width)
    y = readings(r, wave, delta)
    u, v = y["delay"]
    y.update(
        width=width,
        predicted=scale / r,
        ratios=[
            r * u / scale,
            r * BETA * v / scale,
            -y["theta"] * r * r * BETA / (C * scale),
            -y["local"] * r * r / (C * scale),
        ],
    )
    return y


def controls(b, r, energy, g, width=96):
    direct, j = incoming()
    wave = lens.smooth(direct, width)

    def field(weights):
        return lens.smooth(propagate(g, -j[:, None] * weights), width)

    def by_age(age):
        v = 2 * np.sin(W * b[age : age + END + 1] / (2 * K)) ** 2
        return readings(r, wave, field(v))

    total = contrast(b, r)
    # Exact source-on vs blank difference with one encounter on each copy.
    blank = wave[:, None] - field(np.ones_like(total)) / SLOTS
    delta = field(total) / (SLOTS * (4 * r + 1))
    tk = np.arange(END + 1)
    t = tk @ blank**2 / (blank**2).sum(axis=0)
    exact = ((tk[:, None] - t) * delta * (2 * blank + delta)).sum(axis=0) / (
        (blank + delta) ** 2
    ).sum(axis=0)
    return dict(
        by_age={str(age): by_age(age) for age in (0, 240, 280, 300, 330, 500)},
        one_turn=replay(r, b, energy, g, width, w=1),
        weak=replay(r, b, energy, g, width, weak=True),
        per_trial=dict(
            blank=t[:2].tolist(),
            delay=exact[:2].tolist(),
            theta=readings(r, wave, delta)["theta"],
        ),
    )


def run():
    propagation = {r: kernel(r) for r in RANGES}
    data = []
    for s in (9, 15):
        energy, b = packet(s)
        for r in RANGES:
            current = contrast(b, r)
            loc = np.array([r, int(BETA * r)]) - ROW[0]
            weights = (b[: 4 * r + 1, loc] ** 2).sum(axis=0)
            x = ROW[loc]
            normalized = weights * x / (energy * FLUENCE)
            readings_ = [
                replay(r, b, energy, propagation[r], width) for width in (64, 96)
            ]
            data.append(
                dict(
                    s=s,
                    r=r,
                    work=energy,
                    fluence=weights.tolist(),
                    ratio=normalized.tolist(),
                    windows=readings_,
                    contrast=current[0, loc].tolist(),
                )
            )
    return dict(
        visibility=V,
        limit=FLUENCE,
        slots=SLOTS,
        trials=data,
        controls=controls(b, r, energy, propagation[r]),
    )


def verify(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for key in x:
            verify(x[key], y[key])
    elif isinstance(x, list):
        for u, v in zip(x, y, strict=True):
            verify(u, v)
    else:
        np.testing.assert_allclose(x, y, rtol=2e-8, atol=1e-17)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    data = run()
    if p.parse_args().verify:
        if not __debug__:
            raise RuntimeError("Assertions required")
        verify(data, json.loads((HERE / "readings.json").read_text()))
        print("Verified disk work, signed pulse, response bands and timing controls.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
