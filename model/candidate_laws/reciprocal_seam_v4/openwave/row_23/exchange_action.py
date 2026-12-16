"""Staggered rapidity transfer from position and oriented swap reports."""

import json
from pathlib import Path

import numpy as np

from ..row_26 import first_push as push
from . import native_scattering as packets

OUT = Path(__file__).with_suffix(".json")
N = len(push.E)
OCC = push.AMPLITUDE**2 / (1 + push.AMPLITUDE**2)


def solo(v, t):
    """The other coordinate is a spectator, summed out before reading."""
    sites = np.arange(len(v))
    diag = ((-1.0) ** (t + sites)) @ (abs(v) ** 2).sum(axis=1) / 2
    # In the mixed branch the blocked same-site entry is zero.
    fringe = np.triu((v.conj() @ v.T).imag, 1).sum()
    return float(diag + fringe)


def scores(pair, t):
    c = float(np.triu((pair.conj() * pair.T).imag, 1).sum())
    return np.array([solo(pair, t), solo(pair.T, t), c])


def waits(pair, t):
    i = np.arange(len(pair))
    idle = packets.order(len(pair), t)[0] == i
    w = ((-1.0) ** (i + t)) * idle
    return w @ (abs(pair) ** 2).sum(1)


def start(src, probe, ray):
    sig = 1 if probe > src else -1
    v = np.zeros(N, complex)
    L, R = np.array([1, ray]) / np.sqrt(2)
    post = np.array([L, R])[::sig]
    v[probe : probe + 2] = packets.B * post + packets.A * post[::-1]
    pair = np.zeros((N, N), complex)
    pair[:, src : src + 2] = v[:, None] / np.sqrt(2)
    return v, pair


def local(src, probe=8, ray=1, contact=1):
    direction = 1 if probe > src else -1
    d = abs(probe - src) // 2
    v, pair = start(src, probe, ray)
    raw = []
    shift = []
    for t in (d, d + 1, d + 2):
        full = packets.flight(pair, t, contact)
        alone = packets.singles(v, t)[:, None]
        p = OCC * scores(full, t)
        p[0] += (1 - OCC) * solo(alone, t)
        raw.append(p)
        shift.append(
            float(
                direction
                * OCC
                * np.arange(N)
                @ ((abs(full) ** 2).sum(1) - abs(alone[:, 0]) ** 2)
            )
        )
        if t == d:
            wall = OCC * np.array([waits(full, t), waits(full.T, t)])
            wall[0] += (1 - OCC) * waits(alone, t)
        if t == d + 1:
            home = probe - direction * d + int(direction < 0)
            crossed = OCC * abs(full[home, home + direction]) ** 2
            after = full
    gain = direction * (raw[1][:2] - raw[0][:2] + wall)
    return dict(
        source=src,
        probe=probe,
        d=d,
        before=raw[0].tolist(),
        after=raw[1].tolist(),
        wall=wall.tolist(),
        outward=gain.tolist(),
        crossed=float(crossed),
        displacement=shift,
    ), after


def held_bit(pair):
    """Uniform diagonal or one of 15 pairs. Test colour 2 vs 1, random on a miss."""
    sites = range(2, 8)
    odds = [
        float(((abs(pair[:, 3:8:2]) ** 2).sum() - (abs(pair[:, 2:8:2]) ** 2).sum()) / 2)
    ]
    for j in sites:
        for k in range(j + 1, 8):
            a, b = pair[:, j], pair[:, k]
            odds.append(
                float(
                    (np.linalg.norm(a - 1j * b) ** 2 - np.linalg.norm(a + 1j * b) ** 2)
                    / 4
                )
            )
    return float(0.5 + OCC * np.mean(odds))


def report():
    rows = []
    for x in packets.SCALES:
        f, _, g, _ = packets.pilots(x).T
        joint = np.outer(f, g)
        before = scores(joint, 0)
        after = scores(packets.flight(joint, packets.STEPS), packets.STEPS)
        rows.append(dict(x=x, before=before.tolist(), after=after.tolist()))
    near = []
    for contact in (1, -1):
        rec, z = local(4, contact=contact)
        rec.update(contact=contact, held_bit=held_bit(z))
        near.append(rec)
    return dict(
        release=push.waves.step.s.RELEASE,
        manifest=push.waves.step.PIN,
        sites=push.E,
        columns=["P5", "P2", "C52"],
        occupied=OCC,
        short=near,
        symmetric=[local(8 - 2 * d)[0] for d in (1, 3, 4)],
        packets=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
