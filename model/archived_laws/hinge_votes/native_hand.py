"""Run signed pages and a two-quadrature hand on the same twelve port responses."""

from functools import cache
from math import sqrt

import numpy as np
from flint import arb, ctx

from ..fold import frames, instrument as motor, screen as native
from ...executable_model import carrier


@cache
def wiring(level):
    """Hinge triangle order, native gateway on each outgoing side."""
    meta, _, _, faces, sides, _ = next(
        row for row in native.screens() if row[0]["level"] == level
    )
    addr = meta["tri_to_native"]
    edges = {}
    for a, b in carrier.federation(level).external:
        for x, y in ((a, b), (b, a)):
            edges[x // 12, y // 12] = x % 12
    chart = []
    for h in range(len(addr)):
        i = addr[h]
        t = faces[i]
        chart.append(
            tuple(int(edges[i, sides[t[(k + 1) % 3], t[k]]]) for k in range(3))
        )
    return (
        meta["native_sha256"],
        tuple(faces[addr[h]] for h in range(len(addr))),
        tuple(chart),
    )


def ports(screen):
    digest, faces, chart = wiring(screen.level)
    if not np.array_equal(screen.homes, faces):
        raise ValueError("Wrong orientation on native chart")
    return digest, chart


@cache
def calibration():
    return motor.calibration()


def read_page(port, sign, hold=motor.P):
    """Two probes on fresh columns. A blank reading cannot drive the repair."""
    word = motor.expose(frames.ports, sign * np.eye(12)[port], hold)
    decoded = calibration().get(word)
    if decoded is None or decoded[0] != port:
        raise ValueError("Unidentified gateway")
    return decoded[1]


def pages(screen, chart, signs):
    read = np.array(
        [
            [read_page(port, int(sign)) for port, sign in zip(row, values, strict=True)]
            for row, values in zip(chart, signs, strict=True)
        ],
        dtype=np.int8,
    )
    if not np.array_equal(read, -read[screen.across, screen.back]):
        raise ValueError("Inconsistent sides of one page")
    return read


@cache
def pulse(port=None, sign=1):
    v = np.ones(12) / 12 if port is None else sign * np.eye(12)[port]
    return motor.act(v, np.eye(13), motor.P - motor.phi)


def dial(x):
    return tuple(int(np.rint(motor.gain * a)) for a in (x[-1], -sum(x[:12]) / sqrt(12)))


@cache
def table(homes):
    """Unique detector bins of the exact rotation over the full signed range."""
    with ctx.workprec(120):
        delta = arb(12).sqrt() * (arb(str(motor.P)) - (1 + arb(5).sqrt()) / 2)

        def resolve(value):
            v = value * motor.gain
            n = (v + arb(1) / 2).floor().unique_fmpz()
            if n is None or not abs(v - n) < arb(1) / 2:
                raise ValueError("Unresolved bin")
            return int(n)

        readings = {}
        for n in range(-2 * homes, 2 * homes + 1):
            angle = n * delta
            readings[n] = resolve(angle.cos()), resolve(angle.sin())
    return readings


def clock_readings(homes, pair, signed):
    """All compatible version counts without the header, number of copies or schedule."""
    return [
        n - signed
        for n, bins in table(homes).items()
        if pair == bins and 0 <= n - signed < homes
    ]
